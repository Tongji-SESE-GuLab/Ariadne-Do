"""Thin local bridge to the numerical APIs in the AriadneXL environment."""
import contextlib
import json
from pathlib import Path
import sys

from ariadne_xtal import __version__, Cell, Structure
from ariadne_xtal.agent import json_safe
from ariadne_xtal.io import read_cif, read_hkl, write_structure


def read(name, default=None):
    path = Path(name + ".json")
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else default


def physical_covariance(fit, model, options, joint=False):
    """Project the solver covariance out of parameter modes without another fit."""
    if fit.get("covariance") is None:
        return None
    import numpy as np
    from ariadne_xtal.refinement import (RefinementOptions, _Parameterization,
                                          _validate_constraints, _validate_twins,
                                          physical_parameter_jacobian)
    settings = RefinementOptions(**(options if joint else fit["options"]))
    constraints = _validate_constraints(model, read("constraints") if joint else fit.get("constraints"))
    fractions = np.ones(1) if joint else _validate_twins(model, settings)[1]
    space = _Parameterization(model, settings, fit["scale"], fractions, constraints)
    n = len(space.names)
    if list(fit["parameter_names"][:n]) != space.names:
        raise ValueError("AriadneXL parameter names and fitted covariance disagree")
    p = np.asarray(fit["parameters"], dtype=float)[:n]
    cov = np.asarray(fit["covariance"], dtype=float)[:n, :n]
    if cov.shape != (n, n) or not np.all(np.isfinite(cov)):
        raise ValueError("Invalid covariance dimensions or values")
    names, values = space.physical_values(p)
    J = physical_parameter_jacobian(space, p)
    if joint:
        active = np.asarray(fit["active_mask"])[:n] != 0
        omit = np.any(np.abs(J[:, active]) > 1e-10, axis=1)
    else:
        omit = np.array([fit["standard_uncertainties"].get(s) is None
                         and np.linalg.norm(row) > 1e-12 for s, row in zip(names, J)])
    # Draw the full atom block from the *marginal* covariance including
    # correlations with all fitted scale and domain parameters.
    keep = [idx for idx, s in enumerate(names) if "." in s]
    J = J[keep]
    projected = (J @ cov) @ J.T
    if not joint:
        for idx, k in enumerate(keep):
            ref = fit["standard_uncertainties"].get(names[k])
            if ref is not None and not np.isclose(projected[idx, idx], ref**2, atol=1e-17, rtol=2e-6):
                raise ValueError(f"Uncertainty projection mismatch at {names[k]}")
    return {"schema": "ariadne.physical-covariance/1", "basis": "fractional_xyz_cartesian_U",
            "cell": [float(v) for v in read("experiment")["cell"]],
            "elements": {a.label: a.element for a in model.atoms},
            "parameters": [names[k] for k in keep], "values": values[keep].tolist(),
            "unavailable": [names[k] for k in keep if omit[k]],
            "lower": projected[np.tril_indices(len(keep))].tolist()}


def joint_fit(model, observations, options, fields):
    """Keep the AriadneXL objective/optimizer. Evaluate final group intensities
    and symmetry keys in a single batch per immutable model. Aliases exist
    only in this process, which is launched for one refinement.
    """
    import numpy as np
    from ariadne_xtal import joint_refinement as joint

    if str(__version__) != "0.8.0" or len(observations) < 64:
        return joint.refine_observations(model, observations, options, **fields)
    groups = [joint.GaussianStructureGroup(**obs) for obs in observations]
    hkl = np.concatenate([g.hkl for g in groups])
    offsets = np.cumsum([0] + [len(g.hkl) for g in groups])
    # Identity, not a Miller index or rounded position, identifies a group.
    # Repeated measurements and multi-domain overlap rows retain their order.
    sections = {id(g.hkl): slice(i, j) for g, i, j in zip(groups, offsets[:-1], offsets[1:])}
    raw_keys = joint._reflection_keys
    raw_values = joint.calculated_intensities
    keys = raw_keys(model, hkl, [])
    last = None
    used = set()
    stats = {"groups": len(groups), "components": len(hkl), "intensity_batches": 0,
             "group_predictions": 0, "group_keys": 0}

    def grouped_keys(structure, data, twin_laws=None):
        section = sections.get(id(data))
        if section is None or structure is not model or twin_laws:
            return raw_keys(structure, data, twin_laws)
        stats["group_keys"] += 1
        return keys[section]

    def predict(structure, data, scale=1.0, twin_laws=None, twin_fractions=None):
        nonlocal last
        tag = id(data)
        section = sections.get(tag)
        if section is None or twin_laws is not None or twin_fractions is not None:
            return raw_values(structure, data, scale, twin_laws, twin_fractions)
        if last is None or last[0] is not structure or last[1] != scale or tag in used:
            last = (structure, scale, raw_values(structure, hkl, scale=scale))
            used.clear()
            stats["intensity_batches"] += 1
        used.add(tag)
        stats["group_predictions"] += 1
        return last[2][section].copy()

    joint._reflection_keys, joint.calculated_intensities = grouped_keys, predict
    try:
        result = joint.refine_observations(model, groups, options, **fields)
    finally:
        joint._reflection_keys, joint.calculated_intensities = raw_keys, raw_values
    result["ariadne_do_batching"] = stats
    return result


def main():
    job = read("request")
    action = job["action"]
    options = read("options", {})
    if action == "autosolve":
        from ariadne_xtal.autonomy import solve_refine
        # A cloud-evicted .pyc can block an otherwise local import on macOS.
        # Load this lazy module from its installed source if the source is resident.
        if sys.platform == "darwin":
            import importlib.util
            spec = importlib.util.find_spec("ariadne_xtal.hybrid_phasing")
            if spec and spec.cached and spec.origin and Path(spec.cached).exists():
                evicted = 0x40000000
                if Path(spec.cached).stat().st_flags & evicted and not Path(spec.origin).stat().st_flags & evicted:
                    old_prefix = sys.pycache_prefix
                    try:
                        sys.pycache_prefix = str(Path.cwd() / ".bytecode")
                        import ariadne_xtal.hybrid_phasing
                    finally:
                        sys.pycache_prefix = old_prefix
        if set(options) - {"phasing_options", "refinement_options", "options"}:
            raise ValueError("Expected phasing_options, refinement_options or options in autosolve options")
        result = solve_refine(Cell(**job["cell"]) if isinstance(job["cell"], dict) else Cell(*job["cell"]), read_hkl("data.hkl"), job["elements"],
                              spacegroup_candidates=job["spacegroup_candidates"], **options)
        fit = result.get("refinement", {})
    else:
        model = read_cif("model.cif")
        fields = dict(restraints=read("restraints"), constraints=read("constraints"))
        if action == "joint-refine":
            for key in ("phase_relation", "domain_fractions", "refine_domain_fractions"):
                if key in job:
                    fields[key] = job[key]
                elif key in options:
                    fields[key] = options[key]
                options.pop(key, None)
            result = joint_fit(model, read("observations"), options, fields)
        elif action == "refine":
            from ariadne_xtal.refinement import refine
            result = refine(model, read_hkl("data.hkl"), options, **fields).to_dict()
        else:
            raise ValueError("Unknown local calculation")
        fit = result
    if "structure" in fit:
        refined = Structure.from_dict(fit["structure"])
        write_structure(refined, Path("refined.json"))
        write_structure(refined, Path("refined.cif"))
    Path("result.json").write_text(json.dumps(json_safe(result), ensure_ascii=False,
                                             allow_nan=False, separators=(",", ":")) + "\n")
    if "structure" in fit:
        export = {k: fit[k] for k in ("standard_uncertainties", "options") if k in fit}
        if action in ("refine", "joint-refine"):
            try:
                export["physical_covariance"] = physical_covariance(fit, model, options, action=="joint-refine")
                if export["physical_covariance"] is None:
                    export["covariance_note"] = "AriadneXL covariance unavailable for this fit"
            except (ImportError, AttributeError, ValueError, TypeError, KeyError) as exc:
                export["covariance_note"] = f"Could not project parameter covariance: {exc}"
        if action == "joint-refine":
            export["calculated"] = [sum(g["predicted_components"]) for g in fit["groups"]]
        elif action == "refine":
            export["calculated"] = fit["calculated"]
        else:
            # Retain the correspondence to all data, even when an automatic
            # controller fitted a subset or reserved independent audit rows.
            from ariadne_xtal.scattering import calculated_intensities
            export["calculated"] = calculated_intensities(
                refined, read_hkl("data.hkl").hkl, scale=fit["scale"])
            export["roles"] = result["partition"]["roles"]
        Path(".post.json").write_text(json.dumps(json_safe(export), allow_nan=False))
    keys = ("success", "message", "metrics", "scale", "domain_fractions",
            "twin_fractions", "warnings", "rank", "nullity", "status",
            "domain_fraction_estimates", "domain_fraction_status", "domain_fraction_standard_uncertainties",
            "initial_objective", "objective", "jacobian_rank", "n_parameters",
            "diffraction_jacobian_rank", "identifiable", "evaluation_count", "scores", "numeric_backend", "ariadne_do_batching")
    summary = {k: fit[k] for k in keys if k in fit}
    for key in ("status", "selected_candidate", "audit", "audit_evaluations"):
        if key in result:
            summary[key] = result[key]
    return {"engine": "AriadneXL", "version": __version__, "action": action,
            "summary": summary, "model_written": "structure" in fit}


if __name__ == "__main__":
    with contextlib.redirect_stdout(sys.stderr):
        summary = main()
    print(json.dumps(json_safe(summary), ensure_ascii=False, allow_nan=False))
