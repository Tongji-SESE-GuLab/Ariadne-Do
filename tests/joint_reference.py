"""Validate a real HKLF5 fit with the independent AriadneXL numerical API.

The two optimizers may stop at different points. Test predictions and
derivatives at the *same* accepted parameters before comparing endpoints.
Run with the interpreter of AriadneXL 0.8.0.
"""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path

import numpy as np
from scipy import linalg
from ariadne_xtal import Structure, __version__
from ariadne_xtal.derivatives import DiffractionPredictor
from ariadne_xtal.io import read_cif
from ariadne_xtal.refinement import _Parameterization, RefinementOptions, physical_parameter_jacobian
from ariadne_xtal.scattering import calculated_intensities


def load(folder, name):
    return json.loads((folder / (name + ".json")).read_text())


def alerts(job):
    v = load(job / "validation", "report")["reports"][0]
    return Counter((a.get("signature"), a["id"], a["level"], a.get("subject", "")) for a in v["findings"])


def check(job, reference):
    fit = load(job, "result")
    req = load(job, "request")
    assert fit["schema_version"] == "ariadne.joint-structure/1"
    assert fit["success"] and fit["identifiable"]
    assert not fit["component_intensities_were_detwinned"]
    obs = load(job, "observations")
    model = read_cif(job / "model.cif")
    result = Structure.from_dict(load(job, "refined"))
    hkl = np.array([h for o in obs for h in o["hkl"]], dtype=int)
    ids = np.array([k for o in obs for k in o["domain_ids"]], dtype=int)
    bounds = np.cumsum([0] + [len(o["hkl"]) for o in obs])
    which = np.repeat(np.arange(len(obs)), np.diff(bounds))
    weight = np.array([o["R"][0][0] for o in obs])
    target = np.array([o["z"][0] for o in obs])
    params = _Parameterization(model, RefinementOptions(**req.get("options", {})),
                               fit["scale"], np.ones(1), [])
    nbase = len(params.start)
    assert params.names == fit["parameter_names"][:nbase]
    anchor_groups = None
    if "weighting" in fit:
        from ariadne_xtal.refinement import _weights
        scheme = fit["weighting"]
        frozen = load(job, "weighting")
        assert frozen["weighting"] == scheme
        assert frozen["schema"] == "ariadne.joint-weights/1"
        observed = target / weight
        sigma = 1 / weight
        anchors = frozen["anchor_parameters"]
        pilots = fit["performance"].get("weight_pilots", [])
        assert len(anchors) == len(pilots) + 1 == scheme["cycles"]
        for i, anchor in enumerate(anchors):
            at, k, _ = params.unpack(np.asarray(anchor[:nbase]))
            if len(anchor) > nbase:
                f = np.exp([0., *anchor[nbase:]])
                f /= f.sum()
            else:
                f = np.asarray(fit["domain_fractions"])
            intensity = calculated_intensities(at, hkl, scale=k) * f[ids]
            anchor_groups = np.add.reduceat(intensity, bounds[:-1])
            if i:
                costs = (anchor_groups - observed) * weight
                np.testing.assert_allclose(costs @ costs, pilots[i-1]["final_frozen_cost"], rtol=2e-10)
            coefficient = scheme["b"] * (k if scheme["units"] == "absolute" else 1.)
            option = RefinementOptions(weight_a=scheme["a"], weight_b=coefficient)
            weight = np.sqrt(_weights(observed, sigma, anchor_groups, option))
            if i < len(pilots):
                costs = (anchor_groups - observed) * weight
                np.testing.assert_allclose(costs @ costs, pilots[i]["initial_frozen_cost"], rtol=2e-10)
        np.testing.assert_allclose(k, scheme["anchor_scale"], rtol=1e-12)
        np.testing.assert_allclose(coefficient, scheme["b_measured"], rtol=1e-12)
        np.testing.assert_allclose(weight, frozen["sqrt_weight"], rtol=1e-10, atol=2e-12)
        target = observed * weight
    alpha = np.asarray(fit["domain_fractions"])
    np.testing.assert_allclose(alpha.sum(), 1., atol=2e-15, rtol=0.)
    assert np.all(alpha >= 0) and len(fit["groups"]) == len(obs)
    xl = calculated_intensities(result, hkl, scale=fit["scale"]) * alpha[ids]
    components = np.array([v for g in fit["groups"] for v in g["predicted_components"]])
    np.testing.assert_allclose(components, xl, rtol=3e-10, atol=2e-8)
    group_i = np.add.reduceat(xl, bounds[:-1])
    residual = weight * group_i - target
    np.testing.assert_allclose(residual @ residual, fit["objective"], rtol=1e-10)
    np.testing.assert_allclose(residual**2, [o["chi_squared"] for o in fit["groups"]], rtol=1e-8, atol=1e-8)
    with (job / "observations.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == len(obs)
    np.testing.assert_allclose(group_i, [float(r["Icalc"]) for r in rows], rtol=3e-10, atol=2e-8)
    np.testing.assert_allclose(target/weight, [float(r["Iobs"]) for r in rows])
    for o, row, d in zip(obs, rows, fit["groups"]):
        assert d["role"] == "work" and d["label"] == o["label"]
        assert d["n_modes"] == 1 and d["n_components"] == len(o["hkl"])
        assert row["contributions"] == "|".join(" ".join(map(str, h)) + "@" + str(a+1)
                                               for h, a in zip(o["hkl"], o["domain_ids"]))
    x = np.asarray(fit["parameters"])
    base = x[:nbase]
    _, raw, deriv = DiffractionPredictor(params, hkl).evaluate(base)
    np.testing.assert_allclose(raw*alpha[ids], xl, rtol=3e-10, atol=2e-8)
    j = np.zeros((len(obs), len(x)))
    coeff = weight[which] * alpha[ids]
    np.add.at(j[:, :nbase], which, coeff[:, None]*deriv)
    if len(x) > nbase:
        da = (np.diag(alpha) - np.outer(alpha, alpha))[:, 1:]
        np.add.at(j[:, nbase:], which, (weight[which]*raw)[:, None] * da[ids])
    r = linalg.qr(j, mode="r", check_finite=False)[0][:len(x)]
    _, singular, vt = linalg.svd(r, check_finite=False, full_matrices=False)
    cov = (vt.T / singular**2) @ vt
    np.testing.assert_allclose(fit["singular_values"], singular, rtol=1e-7, atol=2e-9)
    np.testing.assert_allclose(fit["covariance"], cov, atol=5e-13, rtol=2e-7)
    if len(x) > nbase:
        su = np.sqrt(np.diag(da @ cov[nbase:, nbase:] @ da.T))
        np.testing.assert_allclose(su, fit["domain_fraction_standard_uncertainties"], rtol=1e-7)
    physical = load(job, "covariance")
    labels, values = params.physical_values(base)
    ix = [i for i, label in enumerate(labels) if "." in label]
    assert physical["parameters"] == [labels[i] for i in ix]
    np.testing.assert_allclose(physical["values"], values[ix], rtol=2e-10, atol=2e-11)
    m = physical_parameter_jacobian(params, base)[ix]
    projected = m @ cov[:nbase, :nbase] @ m.T
    packed = projected[np.tril_indices(len(ix))]
    np.testing.assert_allclose(physical["lower"], packed, atol=1e-14, rtol=1e-6)
    summary = {
        "ariadnexl_version": __version__, "backend": fit["numeric_backend"],
        "groups": len(obs), "contributions": len(hkl), "parameters": len(x),
        "rank": fit["jacobian_rank"], "initial_objective": fit["initial_objective"],
        "objective": fit["objective"], "domain_fractions": alpha.tolist(),
        "domain_fraction_standard_uncertainties": fit["domain_fraction_standard_uncertainties"],
        "same_parameters_max_abs_component_error": float(max(abs(components-xl))),
        "same_parameters_max_abs_group_error": float(max(abs(group_i - np.add.reduceat(components, bounds[:-1])))),
        "same_parameters_max_abs_covariance_error": float(np.max(np.abs(cov-fit["covariance"]))),
        "same_parameters_max_abs_physical_covariance_error": float(np.max(np.abs(packed-physical["lower"]))),
        "same_parameters_max_relative_singular_value_error": float(max(abs(np.asarray(fit["singular_values"])/singular-1))),
    }
    performance = fit.get("performance", {})
    starts = performance.get("starts", [])
    same_initial = fit["initial_objective"]
    if "weighting" in fit:
        np.testing.assert_allclose(scheme["GooF"],np.sqrt((residual@residual)/(len(obs)-len(x))),rtol=2e-10)
        np.testing.assert_allclose(scheme["wR2"],np.linalg.norm(residual)/np.linalg.norm(target),rtol=2e-10)
        np.testing.assert_allclose(scheme["chi_squared_sigma"],np.sum(((group_i-observed)/sigma)**2),rtol=2e-10)
        summary["verified_weighting"] = scheme
    if starts:
        # Reconstruct each starting cost from the unrefined model, retain
        # exact equivalence of the common input start with the legacy run.
        i0 = calculated_intensities(model, hkl, scale=1.)
        assert len({s["label"] for s in starts}) == len(starts)
        for start in starts:
            f = np.asarray(start["fractions"])
            np.testing.assert_allclose(f.sum(), 1., atol=2e-15, rtol=0.)
            y0 = np.add.reduceat(i0*f[ids], bounds[:-1]) * start["scale"]
            if start["label"] == "reweighted":
                np.testing.assert_allclose(start["scale"], scheme["anchor_scale"],rtol=1e-12)
                y0 = anchor_groups
            diff = y0 * weight - target
            np.testing.assert_allclose(diff@diff, start["initial_objective"], rtol=2e-11)
        chosen = next(s for s in starts if s["label"] == performance["selected_start"])
        assert chosen["success"]
        assert chosen["objective"] == min(s["objective"] for s in starts if s["success"])
        np.testing.assert_allclose(chosen["initial_objective"], fit["initial_objective"], rtol=2e-11)
        np.testing.assert_allclose(chosen["objective"], fit["objective"], rtol=2e-11)
        same_initial = next((s["initial_objective"] for s in starts if s["label"]=="input"),None)
        summary["verified_start_count"] = len(starts)
        summary["selected_start"] = chosen["label"]
    if reference:
        old = load(reference, "result")
        assert old["parameter_names"] == fit["parameter_names"]
        assert old["jacobian_rank"] == fit["jacobian_rank"]
        assert old["domain_fraction_status"] == fit["domain_fraction_status"]
        assert old["active_mask"] == fit["active_mask"]
        assert load(reference, "observations") == obs
        assert same_initial is not None, "reference comparison requires a common input seed"
        np.testing.assert_allclose(same_initial, old["initial_objective"], rtol=2e-11)
        assert fit["objective"] <= old["objective"]*(1+2e-8)
        xyz = np.array([a["frac"] for a in fit["structure"]["atoms"]])
        xyz_old = np.array([a["frac"] for a in old["structure"]["atoms"]])
        delta = np.linalg.norm((xyz-xyz_old)@model.cell.matrix.T, axis=1)
        normalized = np.abs(x-old["parameters"]) / np.sqrt(np.diag(old["covariance"]))
        fdelta = abs(alpha-old["domain_fractions"])
        sdelta = abs(np.array(fit["domain_fraction_standard_uncertainties"])-old["domain_fraction_standard_uncertainties"])
        assert max(normalized) < 0.05 and max(delta) < 5e-5
        assert max(fdelta) < 1e-6 and max(sdelta) < 1e-9
        a, b = alerts(reference), alerts(job)
        assert a == b, (a-b, b-a)
        summary["endpoint_comparison"] = {
            "reference_backend": old["numeric_backend"],"reference_objective": old["objective"],
            "max_fraction_change":float(max(fdelta)), "max_fraction_su_change":float(max(sdelta)),
            "max_coordinate_change_A":float(max(delta)),
            "max_parameter_change_in_reference_su":float(max(normalized)),
            "alert_signatures_and_subjects_equal":True,"alerts":sum(a.values())}
    return summary


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--output", type=Path)
    args=parser.parse_args()
    report=json.dumps(check(args.job, args.reference), indent=2,allow_nan=False)
    print(report)
    if args.output:
        args.output.write_text(report+"\n")
