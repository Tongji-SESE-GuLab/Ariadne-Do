use anyhow::{Context, Result, bail, ensure};
use clap::Parser;

use std::path::PathBuf;

pub const HELP: &str = r#"Ariadne Do · single-crystal workbench

Usage: ariadne-do [COMMAND] [OPTIONS] FILE...    ('-' reads standard input)

  review       Prioritize alerts, repeated sites and work residuals from a model, report or fitted job
  evidence     Reopen a fitted job, query groups, alerts, starts or selected covariance
  inspect      Determine data readiness and plan a refinement without writing files
  check        Validate CIF or INS/RES, optionally with --fcf or --hkl (default)
  analyze      All native calculations with detailed tables
  list         List radii, cell, symmetry, sites, Uij or geometry with --items
  table        Publication tables in HTML, PDF, Markdown, LaTeX, CSV or geometry CIF
  hydrogen     Complete hydrogen sites with periodic packing and working Fo-Fc evidence
  geometry     Periodic bonds, angles, torsions, contacts, rings, coordination
  nonsym       Independent molecules, internal symmetry, noncrystallographic relationships
  stereo       Stereocentres, R/S priorities, hand and signed volumes
  coordination Metal valences, ligand identities, coordination shapes and volumes
  measure      --atoms C1,C2[,C3,C4] with optional crystallographic images
  line         Least-squares directions, skew line separation and angle
  centroid     Geometric and mass centres, interplanar distances and slip
  ring         Cremer-Pople puckering for an ordered cyclic selection
  plane        --atoms A,B,C,... [--with X,Y,Z,...] least-squares planes
  fit          Rigid superposition --atoms A,B,C --with D,E,F
  tls          Rigid-body T,L,S displacement fit and bond-length corrections
  symmetry     Metric rotations, additional operations and complete group fits
  newsym       Project all sites and ADPs into a trial group, --sg auto or H-M
  reflections  Structure factors, completeness, scale, residuals and outliers
  twin         Metric twin laws, intensity fits or HKLF5 overlap groups
  absolute     Bijvoet differences, pair coverage and absolute-structure fit
  map          Three-dimensional Fourier synthesis --map result.map
  patterson    Measured intensity map, vector peaks, CCP4 and sections
  rotation     Patterson self-rotation about Cartesian axes at --kappa
  contour      Fourier section through --atoms or normal to --plane-hkl, SVG or CSV
  void         Solvent-accessible cavities, channels and packing index
  squeeze      Iterative solvent contribution, electron counts and optional FAB
  powder       Powder pattern from a model or measured reflections
  draw         Displacement ellipsoids, packing, Newman and reciprocal SVG plots
  view         Interactive 3D HTML (direct, reciprocal) or --format scene
  convert      Export a structure using --format cif|ins|res|xyz|pdb|spf|hkl
  transform    Reindex a model and intensities, shift origin, expand to P1 or a supercell
  reduce       Primitive and Niggli cells, Bravais search and change of basis
  absorption   Analytical or Gaussian shape correction. Use shape.json or DATA --shape FILE
  integrate    Calibrated profile likelihoods, signal and background, --out-dir DIR
  xprep        HKL/MTZ/XDS/Scalepack/CIF, scale, merge, statistics, Laue & absences
  prepare      AriadneXL refinement input, SHELX or Twins preparation --out-dir DIR
  substructure SAD, SIR, MAD, SIRAS or radiation-damage marker amplitudes and phases
  phase        Rust Patterson or dual-space solution from measured intensities
  solve        Phase search and AriadneXL refinement from single-domain observations
  twins-status Read a local Twins experiment status
  twins-audit  Evaluate the final frozen Twins solution
  run          Execute an AriadneXL JSON request in a new --out-dir
  refine       Joint HKLF5 (CPU/CUDA) or AriadneXL refinement --out-dir DIR
  official     Submit one CIF to IUCr only with --submit
  report       Generate a report from a structure or a previously saved report
  read         Import checkCIF HTML, PLATON CHK, text or JSON with repeated alerts
  compare-fits Compare two saved jobs on the same selection families
  compare      Compare two reports or compare a structure with --reference REPORT
  catalog      List validation codes and alert types, or look up one code
  doctor       Show tool versions, local backends and supported operations
  tui          Interactive terminal workbench (also opens saved reports)
  workflow     Execute a JSON recipe, conditions and typed artifact links
  mcp          Serve Model Context Protocol over stdin/stdout, --agent for discovery
  twins        Pass arguments to the installed Ariadne Pro Twins
  platon       Pass subsequent arguments to an installed PLATON executable

Examples:
  ariadne-do newsym model.cif --sg auto --hkl data.hkl --out-dir trial
  ariadne-do check model.cif --fcf data.fcf --deep --mode experiment --json
  ariadne-do report model.cif --engine platon --fcf model.fcf -o results.html
  ariadne-do read checkcif.html --format vrf -o response.cif
  ariadne-do xprep data.hkl --meta experiment.json --json
  ariadne-do xprep data.mtz --columns I,SIGI --merge -o merged.hkl
  ariadne-do xprep XDS_ASCII.HKL --merge -o anomalous.mtz
  ariadne-do prepare model.cif --hkl data.hkl --out-dir job
  ariadne-do refine model.cif --hkl overlaps.hkl --hklf 5 --same-phase --refine-fractions --out-dir fit
  ariadne-do tui
  ariadne-do tui model.cif --fcf model.fcf
  ariadne-do tui . --snapshot --term-size 122x36 -o screen.html
  ariadne-do mcp --agent --root /path/to/project --allow-write
  ariadne-do workflow recipe.json --root /path/to/project --allow-write --pretty

Exit 0: below threshold. Exit 1: findings. Exit 2: input, option or calculation error."#;

#[derive(Parser, Clone, Debug)]
#[command(name="ariadne-do",version,about="Crystal analysis, reflection preparation and checkCIF reports",after_long_help=HELP)]
pub struct Args {
    #[arg(value_name="COMMAND_OR_FILE",num_args=0..)]
    pub files: Vec<String>,
    /// Validation profile
    #[arg(long,default_value="model",value_parser=["model","experiment"])]
    pub mode: String,
    /// Scientific calculations (default), current PLATON conventions or historical IUCr conventions
    #[arg(long,default_value="scientific",value_parser=["scientific","current","archive"])]
    pub rules: String,
    /// Reference period for historical rules, YYYY-MM. By default use publication metadata.
    #[arg(long)]
    pub as_of: Option<String>,
    /// Native Rust calculations or a locally installed PLATON
    #[arg(long,default_value="native",value_parser=["native","rust","platon","checkcif"])]
    pub engine: String,
    #[arg(long, conflicts_with = "hkl")]
    pub fcf: Option<String>,
    /// External observations (HKLF, MTZ, XDS_ASCII, Scalepack or CIF)
    #[arg(long)]
    pub hkl: Option<String>,
    /// AriadneXL GaussianStructureGroup JSON array or {groups: [...]}
    #[arg(long)]
    pub observations: Option<String>,
    #[arg(long,value_parser=clap::value_parser!(u8).range(4..=5))]
    pub hklf: Option<u8>,
    /// Format of a reflection file or --hkl input
    #[arg(long,default_value="auto",value_parser=["auto","hkl","mtz","xds","sca","cif","csv","ariadnexl"])]
    pub reflection_format: String,
    /// MTZ observation labels: I,SIGI or I(+),SIGI(+),I(-),SIGI(-)
    #[arg(long)]
    pub columns: Option<String>,
    /// MTZ integer free-set label, e.g. FreeR_flag
    #[arg(long)]
    pub free_column: Option<String>,
    /// MTZ test-set value. Default 0 for CCP4 FreeR_flag. Set 1 for test=1 files.
    #[arg(long, allow_hyphen_values = true)]
    pub free_value: Option<i32>,
    /// Explicitly export only working rows when a format has no holdout flags
    #[arg(long)]
    pub work_only: bool,
    /// Dataset name or number for MTZ, ISET number for XDS
    #[arg(long)]
    pub dataset: Option<String>,
    /// Frames per scaling batch for XDS files with ZD coordinates
    #[arg(long,value_parser=clap::value_parser!(u32).range(1..=10000000))]
    pub batch_size: Option<u32>,
    /// Select one data block
    #[arg(long)]
    pub block: Option<String>,
    #[arg(long)]
    pub deep: bool,
    /// Include detailed tables in the result
    #[arg(long)]
    pub full: bool,
    #[arg(long)]
    pub json: bool,
    #[arg(long)]
    pub pretty: bool,
    #[arg(short = 'o', long, alias = "out")]
    pub output: Option<PathBuf>,
    #[arg(long)]
    pub format: Option<String>,
    /// Select a named result array for CSV export
    #[arg(long)]
    pub table: Option<String>,
    /// Include a PDF within a report bundle
    #[arg(long)]
    pub pdf: bool,
    /// Send the single named CIF to the official IUCr service
    #[arg(long)]
    pub submit: bool,
    #[arg(long,default_value="full",value_parser=["model","full","publication"])]
    pub profile: String,
    /// Store the original IUCr HTML response
    #[arg(long)]
    pub raw_report: Option<PathBuf>,
    /// New directory to create for exported datasets
    #[arg(long)]
    pub out_dir: Option<PathBuf>,
    #[arg(long,value_parser=["A","B","C","G","none"])]
    pub fail_on: Option<String>,
    /// External report to compare against, preserving its original alerts
    #[arg(long)]
    pub reference: Option<String>,
    /// JSON mapping of VRF field names to author responses
    #[arg(long)]
    pub responses: Option<String>,
    #[arg(long, default_value = "ABC")]
    pub vrf_levels: String,
    /// Path for a new CCP4 map
    #[arg(long)]
    pub map: Option<PathBuf>,
    #[arg(long,default_value="difference",value_parser=["difference","fo","fc","2fo-fc","patterson","solvent"])]
    pub map_type: String,
    /// Validation uses Fc > 4 sigma(F) on experiment FCF, observed uses I > 2 sigma(I)
    #[arg(long,default_value="auto",value_parser=["auto","all","observed","validation"])]
    pub map_selection: String,
    /// Section normal in reciprocal indices h,k,l (default 0,0,1)
    #[arg(long, allow_hyphen_values = true, conflicts_with = "atoms")]
    pub plane_hkl: Option<String>,
    /// Fractional section centre x,y,z, or an atom label
    #[arg(long, allow_hyphen_values = true)]
    pub center: Option<String>,
    /// Plane through selected atoms, perpendicular to a line, or angle bisector
    #[arg(long,default_value="plane",value_parser=["plane","perp","bisector"])]
    pub section_mode: String,
    /// Distance in Å along the section normal
    #[arg(long, default_value_t = 0., allow_hyphen_values = true)]
    pub section_offset: f64,
    /// Width,height in Å for the density section
    #[arg(long, default_value = "10,8")]
    pub span: String,
    /// Number of samples across the longer side
    #[arg(long, default_value_t = 301)]
    pub samples: usize,
    /// Use work intensities instead of a structural model
    #[arg(long)]
    pub measured: bool,
    /// Inner integration radius in angstroms for self rotation
    #[arg(long, default_value_t = 1.0)]
    pub inner_radius: f64,
    /// Self-rotation angle in degrees
    #[arg(long, default_value_t = 180.0)]
    pub kappa: f64,
    /// Maximum axis spacing in degrees
    #[arg(long, default_value_t = 5.0)]
    pub angular_step: f64,
    /// Comma-separated contour levels, in map units
    #[arg(long, allow_hyphen_values = true)]
    pub levels: Option<String>,
    /// Show site projections within this distance of the section in Å
    #[arg(long, default_value_t = 0.45)]
    pub slab: f64,
    #[arg(long)]
    pub fab: Option<PathBuf>,
    /// Partial complex structure factors (FAB), e.g. the output of squeeze --fab
    #[arg(long)]
    pub solvent_factors: Option<String>,
    /// Use fixed FAB terms or refine their scale and optionally a displacement parameter
    #[arg(long,value_parser=["fixed","scale","scale-u"])]
    pub solvent_fit: Option<String>,
    #[arg(long, default_value_t = 8)]
    pub cycles: usize,
    /// List or publication tables (comma-separated)
    #[arg(long)]
    pub items: Option<String>,
    /// Element filter for lists and publication tables, e.g. Cu,O or metals
    #[arg(long)]
    pub include: Option<String>,
    /// Suppress specified elements in lists and publication tables
    #[arg(long)]
    pub exclude: Option<String>,
    /// JSON of covalent radii in Å and explicit pair cutoffs, e.g. {"Cu":1.3,"Cu-O":2.45}
    #[arg(long)]
    pub bond_radii: Option<String>,
    /// Add a crystallographic bond orbit, for example C1,O1@2_565. Repeatable
    #[arg(long)]
    pub join: Vec<String>,
    /// Remove a crystallographic bond orbit. Repeatable
    #[arg(long)]
    pub detach: Vec<String>,
    /// Optional H···A and D···A cutoffs (Å) in the geometry hydrogen-bond search
    #[arg(long)]
    pub hbond_ha: Option<f64>,
    #[arg(long)]
    pub hbond_da: Option<f64>,
    /// Minimum D–H···A angle in degrees
    #[arg(long)]
    pub hbond_angle: Option<f64>,
    /// Normalize donor bonds to given lengths (Å), e.g. N=1.015,O=0.983
    #[arg(long)]
    pub normalize_dh: Option<String>,
    /// Largest circuit to include in geometry calculations
    #[arg(long,default_value_t=12,value_parser=clap::value_parser!(u8).range(3..=64))]
    pub max_ring: u8,
    /// JSON dictionary of van der Waals radii in angstrom
    #[arg(long)]
    pub radii: Option<String>,
    /// AriadneXL physical parameter covariance JSON for this model
    #[arg(long)]
    pub covariance: Option<String>,
    /// Enforce nonnegative solvent density after each iteration
    #[arg(long)]
    pub positive: bool,
    #[arg(long, default_value_t = 1.2)]
    pub probe: f64,
    #[arg(long, default_value_t = 0.25)]
    pub grid: f64,
    #[arg(long, default_value_t = 0.10)]
    pub tolerance: f64,
    #[arg(long, default_value_t = 4.0)]
    pub radius: f64,
    /// Comma-separated labels with optional label@2_565 syntax
    #[arg(long)]
    pub atoms: Option<String>,
    /// Tensor least squares by Frobenius norm or reported component uncertainties
    #[arg(long,default_value="uniform",value_parser=["uniform","su"])]
    pub tls_weights: String,
    #[arg(long)]
    pub with: Option<String>,
    #[arg(long)]
    pub meta: Option<String>,
    /// Direct cell a,b,c,alpha,beta,gamma
    #[arg(long)]
    pub cell: Option<String>,
    #[arg(long)]
    pub sg: Option<String>,
    #[arg(long)]
    pub wavelength: Option<f64>,
    #[arg(long)]
    pub formula: Option<String>,
    #[arg(long)]
    pub z: Option<f64>,
    #[arg(long)]
    pub d_min: Option<f64>,
    #[arg(long)]
    pub d_max: Option<f64>,
    #[arg(long, default_value_t = 10)]
    pub shells: usize,
    /// Strictly decreasing interior d spacings in Å, e.g. 4,2,1.5
    #[arg(long)]
    pub d_shells: Option<String>,
    /// Compare on the supplied scales. Repeat with paths or JSON source descriptors
    #[arg(long)]
    pub correlate: Vec<String>,
    /// Per-batch and common-family intensity statistics on the work set
    #[arg(long)]
    pub batch_stats: bool,
    /// Independent measured density (g cm^-3) for evaluating formula units per cell
    #[arg(long)]
    pub density: Option<f64>,
    /// Label the output reflection dataset and MTZ header
    #[arg(long)]
    pub dataset_name: Option<String>,
    #[arg(long,default_value="separate",value_parser=["merge","separate"])]
    pub friedel: String,
    /// Fractional offset added after the basis change, e.g. 1/4,0,0
    #[arg(long, allow_hyphen_values = true)]
    pub shift: Option<String>,
    /// Expand to explicit P1 symmetry images
    #[arg(long)]
    pub p1: bool,
    /// Replicate an explicit P1 supercell (a,b,c counts)
    #[arg(long, conflicts_with = "reindex")]
    pub supercell: Option<String>,
    /// Largest absolute principal strain for Bravais candidates (fraction)
    #[arg(long, default_value_t = 0.004)]
    pub lattice_strain: f64,
    /// Reciprocal matrix h' = H h, primitive, niggli or bravais:cF etc.
    #[arg(long, allow_hyphen_values = true)]
    pub reindex: Option<String>,
    /// Preserve direction cosines under reindexing. Use basis,order,first e.g. reciprocal,paired,source
    #[arg(long)]
    pub cosines: Option<String>,
    /// Destination cosine convention. Defaults to the input convention
    #[arg(long)]
    pub export_cosines: Option<String>,
    /// Crystal shape, psi scan and beam geometry JSON for one observation file
    #[arg(long, visible_alias = "psi-scan")]
    pub shape: Option<String>,
    /// Independent JSON or CSV beam geometry table in measured group order
    #[arg(long)]
    pub rays: Option<String>,
    /// Linear absorption coefficient in inverse mm
    #[arg(long)]
    pub mu: Option<f64>,
    /// Analytical face partition or independent Gaussian quadrature
    #[arg(long,default_value="analytical",value_parser=["analytical","gauss"])]
    pub integration: String,
    /// Order in each dimension of Gaussian quadrature
    #[arg(long, default_value_t = 16)]
    pub order: usize,
    /// Additional HKLF4 sources to scale onto the first. Use paths or JSON descriptors
    #[arg(long)]
    pub combine: Vec<String>,
    /// Robust intensity scale per batch based on common reflections
    #[arg(long)]
    pub scale_batches: bool,
    /// Marker experiment. Give native first, except for RIP/RIPAS (after, before)
    #[arg(long,default_value="sad",value_parser=["sad","mad","sir","siras","rip","ripas"])]
    pub method: String,
    /// Marker atom element for the substructure
    #[arg(long)]
    pub marker: Option<String>,
    /// Expected number of marker sites per asymmetric unit
    #[arg(long)]
    pub sites: Option<usize>,
    /// Pairs of f-prime,f-double-prime in electrons, separated by semicolons
    #[arg(long, allow_hyphen_values = true)]
    pub dispersion: Option<String>,
    /// Treat each derivative file as already on the same intensity scale
    #[arg(long)]
    pub common_scale: bool,
    /// Leave-one-out local SAD correction, nearest neighbouring pairs
    #[arg(long)]
    pub local_scale: Option<usize>,
    /// Multiply marker amplitudes and sigmas by exp(B s²), s=sin(theta)/lambda
    #[arg(long, default_value_t = 0., allow_hyphen_values = true)]
    pub effective_b: f64,
    /// Normalize sigmas by repeated working observations
    #[arg(long)]
    pub normalize_sigmas: bool,
    /// Transfer free families from an MTZ or CSV in the output index basis
    #[arg(long, conflicts_with = "holdout")]
    pub free_from: Option<String>,
    #[arg(long, requires = "free_from")]
    pub flag_label: Option<String>,
    #[arg(long, requires = "free_from")]
    pub flag_value: Option<i32>,
    /// Merge exact index repeats only
    #[arg(long,conflicts_with_all=["merge","amplitudes","expand_reflections"])]
    pub merge_identical: bool,
    /// Generate symmetry-related copies of merged intensities in P1
    #[arg(long,conflicts_with_all=["p1","supercell","amplitudes"])]
    pub expand_reflections: bool,
    /// Constant, isotropic or symmetry-constrained anisotropic intensity adjustment
    #[arg(long,default_value="constant",value_parser=["constant","isotropic","anisotropic"])]
    pub scale_model: String,
    /// Remove inconsistent observations with at least two other equivalents
    #[arg(long)]
    pub reject_sigma: Option<f64>,
    /// Exclude systematic absences from exported observations
    #[arg(long)]
    pub omit_absent: bool,
    /// French-Wilson amplitudes and uncertainties from merged signed intensities
    #[arg(long)]
    pub amplitudes: bool,
    /// Supply an absolute Wilson mean (before epsilon) instead of fitting work shells
    #[arg(long, requires = "amplitudes")]
    pub wilson_mean: Option<f64>,
    /// Export merged observations
    #[arg(long)]
    pub merge: bool,
    #[arg(long,default_value="ariadnexl",value_parser=["ariadnexl","shelx","twins"])]
    pub target: String,
    /// Confirm one common structural phase across HKLF5 domains
    #[arg(long)]
    pub same_phase: bool,
    /// Initial fractions for all indexed domains, in 1-based domain order
    #[arg(long)]
    pub domain_fractions: Option<String>,
    /// Fully overlapped HKLF4 twin: inversion, reported, k,h,-l or a row-major matrix
    #[arg(long, allow_hyphen_values = true)]
    pub twin_law: Option<String>,
    /// Number of generator powers, negative even values include inversion partners
    #[arg(long, allow_hyphen_values = true)]
    pub twin_domains: Option<i32>,
    /// Refine HKLF5 domain fractions jointly with the structure
    #[arg(long)]
    pub refine_fractions: bool,
    /// HKLF5 start strategy. Multistart shares a single model and scores every converged fit.
    #[arg(long,default_value="direct",value_parser=["direct","profile","multistart"])]
    pub strategy: String,
    /// Additional comma-separated fraction vector for multistart. Repeat up to eight times.
    #[arg(long)]
    pub start_fractions: Vec<String>,
    /// Job evidence query
    #[arg(long,default_value="summary",value_parser=["summary","starts","performance","review","alerts","comparison","diagnostics","observations","modes","covariance","orientation","chemical","hydrogen","instructions","publication","symmetry"])]
    pub topic: String,
    /// One-based group index, as listed in observations.csv
    #[arg(long)]
    pub group: Option<usize>,
    /// Find any contribution with this Miller index h,k,l
    #[arg(long, allow_hyphen_values = true)]
    pub reflection: Option<String>,
    /// Minimum absolute standardized residual
    #[arg(long, default_value_t = 0.)]
    pub min_z: f64,
    /// Maximum observation groups, largest absolute residual first
    #[arg(long, default_value_t = 10)]
    pub top: usize,
    /// Comma-separated physical parameter labels, e.g. Ni1.x,Ni1.y
    #[arg(long)]
    pub parameters: Option<String>,
    /// Reserve a fraction of independent reflection families (0 < f < 1), using --seed
    #[arg(long)]
    pub holdout: Option<f64>,
    /// Reserve independent families for comparing models, distinct from --holdout
    #[arg(long)]
    pub selection: Option<f64>,
    /// Include the reserved audit score in a paired report after model selection
    #[arg(long)]
    pub show_audit: bool,
    /// Use reported or a,b for frozen weights w=1/(sigma²+(aP)²+bP) on total intensities
    #[arg(long)]
    pub joint_weights: Option<String>,
    /// Freeze the weights for each outer cycle (default 4)
    #[arg(long)]
    pub weight_cycles: Option<usize>,
    /// Units of the empirical b coefficient. Measured follows the input file. Absolute accounts for the intensity scale
    #[arg(long,value_parser=["measured","absolute"])]
    pub weight_units: Option<String>,
    /// HKLF4 and HKLF5 solver. auto selects a native backend for supported models
    #[arg(long,visible_alias="backend",default_value="auto",value_parser=["auto","cpu","cpu-mixed","cuda","cuda-mixed","ariadnexl"])]
    pub joint_backend: String,
    /// Check the refined model and produce an editable local report
    #[arg(long,default_value="model",value_parser=["model","experiment","none"])]
    pub post_check: String,
    /// ADP initialization for AriadneXL. Auto preserves input models and promotes well-determined solutions
    #[arg(long,default_value="auto",value_parser=["auto","input","isotropic","anisotropic"])]
    pub adp: String,
    /// Empirical extinction of summed intensities. fit, reported, none, x or fixed=x
    #[arg(long)]
    pub extinction: Option<String>,
    /// Babinet bulk-solvent model. fit, reported, g,U or fixed=g,U
    #[arg(long)]
    pub swat: Option<String>,
    /// Apply MERG, SHEL and OMIT treatment including the negative-intensity floor to raw observations
    #[arg(long)]
    pub shelx_reduction: bool,
    /// Translate active SHELX geometry, FVAR, occupancy and riding records into native controls
    #[arg(long)]
    pub shelx_controls: bool,
    /// Hydrogen treatment. The hydrogen command defaults to auto
    #[arg(long,default_value="input",value_parser=["input","auto","riding","restrained","independent"])]
    pub hydrogen: String,
    /// Select parents and specify their geometry, for example C1=CH3,N3=NH2,O2=OH
    #[arg(long)]
    pub h_sites: Option<String>,
    /// Starting model for solve, or native phase retrieval algorithm
    #[arg(long,default_value="auto",value_parser=["auto","patterson","dual-space","ariadnexl"])]
    pub phasing: String,
    /// Candidate phase searches
    #[arg(long, default_value_t = 6)]
    pub trials: usize,
    /// Cycles per dual-space phase search
    #[arg(long, default_value_t = 200)]
    pub iterations: usize,
    #[arg(long, default_value_t = 1729)]
    pub seed: u64,
    /// Twin experiment identifier, e.g. B01
    #[arg(long, default_value = "B01")]
    pub case: String,
    /// JSON options passed to AriadneXL
    #[arg(long)]
    pub options: Option<String>,
    #[arg(long)]
    pub restraints: Option<String>,
    #[arg(long)]
    pub constraints: Option<String>,
    /// Lower bound of the powder scan in degrees 2-theta
    #[arg(long, default_value_t = 0.)]
    pub start: f64,
    /// Lorentzian fraction of the pseudo-Voigt profile
    #[arg(long, default_value_t = 0.4)]
    pub eta: f64,
    #[arg(long, default_value_t = 60.)]
    pub two_theta: f64,
    #[arg(long, default_value_t = 0.02)]
    pub step: f64,
    #[arg(long, default_value_t = 0.13)]
    pub fwhm: f64,
    /// Ellipsoid probability, percent
    #[arg(long, default_value_t = 50.)]
    pub probability: f64,
    #[arg(long,default_value="ortep",value_parser=["ortep","ball","wire","newman","polyhedra","reciprocal"])]
    pub style: String,
    #[arg(long,default_value="auto",value_parser=["auto","all","none"])]
    pub labels: String,
    #[arg(long)]
    pub hide_h: bool,
    #[arg(long, default_value_t = 0, allow_hyphen_values = true)]
    pub layer: i32,
    #[arg(long)]
    pub packing: bool,
    #[arg(long, default_value = "auto", allow_hyphen_values = true)]
    pub view: String,
    /// Restrict the initial MCP tool list to a small, discoverable interface
    #[arg(long)]
    pub agent: bool,
    /// MCP and workflow workspace root
    #[arg(long)]
    pub root: Option<PathBuf>,
    /// Initialize the CUDA context on MCP/TUI startup (CUDA build only)
    #[arg(long)]
    pub prewarm_cuda: bool,
    /// Allow the MCP server to create files under its root
    #[arg(long)]
    pub allow_write: bool,
    /// Allow the MCP server to run installed local programs
    #[arg(long)]
    pub allow_external: bool,
    /// Render the TUI once. Use -o screen.html for a colour facsimile.
    #[arg(long)]
    pub snapshot: bool,
    /// Snapshot terminal size in columns x rows, e.g. 120x34
    #[arg(long, requires = "snapshot")]
    pub term_size: Option<String>,
    /// Start at home, a named TUI view, or a tab number from 1 to 9
    #[arg(long)]
    pub tui_page: Option<String>,
    #[arg(long, default_value_t = 180)]
    pub timeout: u64,
    #[arg(skip)]
    pub command: String,
    #[arg(skip)]
    pub session: bool,
    #[arg(skip)]
    pub native_only: bool,
}
pub const COMMANDS: &[&str] = &[
    "inspect",
    "evidence",
    "review",
    "check",
    "analyze",
    "list",
    "table",
    "geometry",
    "hydrogen",
    "coordination",
    "stereo",
    "nonsym",
    "measure",
    "line",
    "centroid",
    "ring",
    "plane",
    "fit",
    "tls",
    "symmetry",
    "newsym",
    "reflections",
    "twin",
    "absolute",
    "map",
    "contour",
    "patterson",
    "rotation",
    "void",
    "squeeze",
    "powder",
    "draw",
    "convert",
    "transform",
    "reduce",
    "absorption",
    "integrate",
    "xprep",
    "substructure",
    "phase",
    "prepare",
    "refine",
    "solve",
    "run",
    "twins-status",
    "twins-audit",
    "report",
    "read",
    "official",
    "compare",
    "compare-fits",
    "doctor",
    "catalog",
    "tui",
    "mcp",
    "workflow",
    "platon",
];
impl Args {
    pub(crate) fn resolve_command(&mut self) -> Option<String> {
        let cmd = self.files.first().map(String::as_str).unwrap_or("");
        let canonical = match cmd {
            "sad" | "mad" | "sir" | "siras" | "rip" | "ripas" => {
                self.method = cmd.into();
                "substructure"
            }
            "view" => {
                if self.format.is_none()
                    && self.output.as_ref().and_then(|p| p.extension()).is_none()
                {
                    self.format = Some("html".into())
                }
                "draw"
            }
            "bravais" => "reduce",
            "info" => "list",
            "tables" => "table",
            "validate" | "checkcif" => "check",
            "geom" | "calc" | "intra" | "inter" | "hbonds" | "rdf" => "geometry",
            "coordn" | "metal" | "bvs" | "bondvalence" | "polyhedra" => "coordination",
            "chirality" | "chiral" => "stereo",
            "ncs" | "molecules" => "nonsym",
            "tma" => "tls",
            "dist" | "angle" | "torsion" => "measure",
            "lspl" => "plane",
            "addsym"
                if self.out_dir.is_some()
                    || self.shift.is_some()
                    || self
                        .output
                        .as_ref()
                        .is_some_and(|x| x.extension().is_some_and(|v| v == "cif")) =>
            {
                "newsym"
            }
            "addsym" | "lepage" => "symmetry",
            "twinrotmat" => "twin",
            "bijvoet" => "absolute",
            "solv" | "voids" | "kpi" => "void",
            "ortep" | "plot" => "draw",
            "packing" => {
                self.packing = true;
                "draw"
            }
            "newman" => {
                self.style = "newman".into();
                "draw"
            }
            "reciprocal" => {
                self.style = "reciprocal".into();
                "draw"
            }
            "fcf" => "reflections",
            "prep" | "spacegroup" => "xprep",
            "merge" => {
                self.merge = true;
                "xprep"
            }
            "reindex" | "expand" | "supercell" => {
                if cmd == "expand" {
                    self.p1 = true
                }
                "transform"
            }
            "absg" => {
                self.integration = "gauss".into();
                "absorption"
            }
            "abst" | "psi" => "absorption",
            "patterson" | "rotation" => {
                self.map_type = "patterson".into();
                cmd
            }
            "vrf" => {
                self.format = Some("vrf".into());
                "report"
            }
            other => other,
        };
        COMMANDS.contains(&canonical).then(|| canonical.to_owned())
    }
    pub fn normalize(&mut self) -> Result<()> {
        if let Some(command) = self.resolve_command() {
            self.command = command;
            self.files.remove(0);
        } else {
            self.command = "check".into()
        }
        ensure!(
            self.command == "tui"
                || (!self.snapshot && self.term_size.is_none() && self.tui_page.is_none()),
            "use --snapshot, --term-size and --tui-page with tui"
        );
        if matches!(self.command.as_str(), "list" | "table") {
            if self.items.is_none()
                && self
                    .files
                    .first()
                    .is_some_and(|s| crate::tables::item(s).is_some())
            {
                self.items = Some(self.files.remove(0));
            }
            if self.files.is_empty()
                && self
                    .items
                    .as_deref()
                    .is_some_and(|s| crate::tables::item(s) == Some("radii"))
            {
                self.files.push("-".into())
            }
        } else {
            ensure!(
                self.items.is_none() && self.include.is_none() && self.exclude.is_none(),
                "--items, --include and --exclude require list or table"
            )
        }
        if !self.join.is_empty() || !self.detach.is_empty() || self.bond_radii.is_some() {
            ensure!(
                matches!(
                    self.command.as_str(),
                    "list"
                        | "table"
                        | "geometry"
                        | "coordination"
                        | "draw"
                        | "tls"
                        | "hydrogen"
                        | "nonsym"
                        | "stereo"
                        | "analyze"
                        | "tui"
                ),
                "choose a geometry or drawing command for connectivity edits"
            );
            ensure!(
                self.join.len() + self.detach.len() <= 500,
                "use up to 500 connectivity edits"
            )
        }
        if self.hbond_ha.is_some()
            || self.hbond_da.is_some()
            || self.hbond_angle.is_some()
            || self.normalize_dh.is_some()
        {
            ensure!(
                matches!(self.command.as_str(), "geometry" | "analyze"),
                "custom hydrogen-bond searches require geometry or analyze"
            );
            for x in [self.hbond_ha, self.hbond_da].into_iter().flatten() {
                ensure!(
                    (0.4..=10.).contains(&x),
                    "hydrogen-bond distance must be 0.4 to 10 Å"
                )
            }
            ensure!(
                self.hbond_angle.is_none_or(|v| (0.0..=180.).contains(&v)),
                "hydrogen-bond angle must be 0 to 180 degrees"
            );
            crate::interactions::HydrogenSearch::from_args(self)?;
        }
        if self.engine == "rust" {
            self.engine = "native".into()
        }
        if self.command == "newsym" {
            ensure!(
                !self.p1 && self.supercell.is_none() && !self.omit_absent && self.map.is_none(),
                "use transform for explicit P1 expansion, supercells or reflection omission"
            );
            ensure!(
                matches!(
                    self.output_format().as_str(),
                    "cif"
                        | "ariadnexl"
                        | "axl"
                        | "ins"
                        | "res"
                        | "xyz"
                        | "pdb"
                        | "spf"
                        | "html"
                        | "md"
                        | "csv"
                        | "pdf"
                        | "json"
                        | "text"
                        | "txt"
                        | "plain"
                ),
                "use newsym for model export, or --out-dir to include observations"
            );
        }
        if crate::basis::active(self) {
            ensure!(
                matches!(
                    self.command.as_str(),
                    "newsym"
                        | "transform"
                        | "convert"
                        | "xprep"
                        | "phase"
                        | "prepare"
                        | "refine"
                        | "solve"
                ),
                "use transform, xprep or prepare for basis changes"
            )
        }
        if self.fab.is_some() {
            ensure!(self.command == "squeeze", "--fab requires squeeze")
        }
        if self.map_type == "solvent" && self.command == "map" {
            self.command = "squeeze".into()
        }
        if self.command == "squeeze" {
            ensure!(
                self.map_selection != "validation",
                "squeeze uses --map-selection all or observed"
            );
            self.map_type = "solvent".into()
        }
        if self.measured {
            ensure!(
                matches!(self.command.as_str(), "powder" | "rotation" | "patterson")
                    || self.command == "draw" && self.style == "reciprocal"
                    || matches!(self.command.as_str(), "map" | "contour")
                        && self.map_type == "patterson",
                "--measured needs powder, reciprocal or a Patterson map"
            )
        }
        if self.command == "rotation" {
            ensure!(
                self.kappa > 0.
                    && self.kappa <= 180.
                    && (1.0..=30.0).contains(&self.angular_step)
                    && (16..=3000).contains(&self.samples)
                    && (0.0..self.radius).contains(&self.inner_radius)
                    && (1..=30).contains(&self.top),
                "use 0 < kappa ≤ 180°, step 1–30°, 16–3000 samples per shell, 0 ≤ inner radius < radius and 1–30 peaks"
            );
            if self.output_format() == "csv" && self.table.is_none() {
                self.table = Some("rotation_peaks".into())
            }
        }
        if matches!(self.command.as_str(), "contour" | "patterson") {
            ensure!(
                self.map_selection != "validation" || self.map_type == "difference",
                "validation selection requires a difference map"
            );
            ensure!(
                (9..=1001).contains(&self.samples)
                    && (0.0..=12.).contains(&self.slab)
                    && self.section_offset.abs() <= 10000.,
                "use 9–1001 samples, slab up to 12 Å and finite offset"
            );
        }
        if matches!(self.command.as_str(), "contour" | "map")
            || self.map.is_some()
            || self.command == "analyze"
            || self.command == "reflections"
            || self.command == "squeeze"
        {
            self.deep = true
        }
        if matches!(
            self.command.as_str(),
            "analyze"
                | "geometry"
                | "coordination"
                | "stereo"
                | "nonsym"
                | "reflections"
                | "twin"
                | "absolute"
                | "xprep"
                | "symmetry"
                | "void"
                | "squeeze"
                | "powder"
                | "tui"
        ) {
            self.full = true
        }
        if self.command == "reduce" && self.files.is_empty() && self.cell.is_some() {
            self.files.push("-".into())
        }
        if self.files.is_empty()
            && !matches!(self.command.as_str(), "mcp" | "doctor" | "catalog" | "tui")
        {
            bail!("a file argument is required")
        }
        if self.covariance.is_some() {
            ensure!(
                self.engine != "platon"
                    && matches!(
                        self.command.as_str(),
                        "review"
                            | "check"
                            | "analyze"
                            | "list"
                            | "table"
                            | "report"
                            | "compare"
                            | "geometry"
                            | "measure"
                            | "plane"
                            | "line"
                            | "centroid"
                            | "ring"
                            | "fit"
                            | "tui"
                    ),
                "use --covariance with a native structure or geometry analysis"
            )
        }
        if self.files.len() > 1
            && (self.fcf.is_some()
                || self.hkl.is_some()
                || self.map.is_some()
                || self.covariance.is_some()
                || self.out_dir.is_some() && !(self.command == "compare" && self.files.len() == 2)
                || self.reference.is_some()
                || self.fab.is_some())
        {
            bail!("use one structure per external file or dataset")
        }
        ensure!(
            self.files.iter().filter(|x| *x == "-").count() <= 1,
            "stdin specified twice"
        );
        ensure!(
            (0.0..=0.05).contains(&self.lattice_strain),
            "use a lattice strain limit between 0 and 0.05"
        );
        ensure!(
            (0.05..=2.).contains(&self.grid) && (0.0..=8.).contains(&self.probe),
            "grid must be 0.05–2.0 A and probe 0–8 A"
        );
        ensure!(
            (1..=100).contains(&self.cycles) && (1..=100).contains(&self.shells),
            "cycles and shells must be 1–100"
        );
        ensure!(
            (0.00001..=1.).contains(&self.tolerance) && (0.1..=25.).contains(&self.radius),
            "invalid distance tolerance or radius"
        );
        ensure!(
            self.wavelength.is_none_or(|v| v > 0. && v.is_finite())
                && self.z.is_none_or(|v| v > 0. && v.is_finite()),
            "invalid wavelength or Z"
        );
        ensure!(
            self.d_min.is_none_or(|v| v > 0. && v.is_finite())
                && self.d_max.is_none_or(|v| v > 0. && v.is_finite())
                && self.d_min.zip(self.d_max).is_none_or(|(x, y)| x <= y),
            "invalid resolution range"
        );
        ensure!(
            (1..=7200).contains(&self.timeout),
            "timeout must be 1–7200 seconds"
        );
        if let Some(date) = &self.as_of {
            ensure!(
                self.rules == "archive"
                    && matches!(
                        self.command.as_str(),
                        "review"
                            | "check"
                            | "report"
                            | "compare"
                            | "analyze"
                            | "geometry"
                            | "tui"
                            | "reflections"
                    )
                    && self.engine != "platon"
                    && self.engine != "checkcif",
                "--as-of selects the period for a native --rules archive calculation"
            );
            ensure!(
                date.len() == 7
                    && date.as_bytes()[4] == b'-'
                    && date
                        .bytes()
                        .enumerate()
                        .all(|(k, v)| k == 4 || v.is_ascii_digit())
                    && (1900..=2100).contains(&date[..4].parse::<u32>()?)
                    && (1..=12).contains(&date[5..].parse::<u32>()?),
                "expected --as-of YYYY-MM"
            );
        }
        ensure!(
            self.vrf_levels.chars().all(|x| "ABCG".contains(x)) && !self.vrf_levels.is_empty(),
            "invalid VRF levels"
        );
        ensure!(
            (1..=64).contains(&self.trials) && (5..=4000).contains(&self.iterations),
            "use 1–64 trials and 5–4000 iterations"
        );
        if self.d_shells.is_some()
            || self.batch_stats
            || self.density.is_some()
            || !self.correlate.is_empty()
            || self.dataset_name.is_some()
        {
            ensure!(
                self.command == "xprep",
                "use xprep for dataset and composition statistics"
            );
            ensure!(
                self.correlate.len() <= 16
                    && (self.correlate.is_empty()
                        || self.combine.is_empty() && !crate::basis::active(self)),
                "compare up to 16 datasets in a common setting before combining"
            );
            ensure!(
                self.density.is_none_or(|v| v.is_finite() && v > 0.),
                "expected a positive experimental density"
            );
            ensure!(
                self.dataset_name.as_ref().is_none_or(|s| !s.is_empty()
                    && s.len() <= 60
                    && s.chars()
                        .all(|c| c.is_ascii_alphanumeric() || "_.-".contains(c))),
                "dataset name must have 1 to 60 letters, digits, underscores, dots or hyphens"
            );
        }
        if self.command == "substructure" {
            ensure!(
                self.files.len() == 1
                    && self.friedel == "separate"
                    && !self.scale_batches
                    && !self.normalize_sigmas
                    && self.reject_sigma.is_none()
                    && !self.merge
                    && self.target != "twins",
                "provide independent signed observations. Use --combine for derivative files and pre-scale individual batches with xprep"
            );
            ensure!(
                self.local_scale
                    .is_none_or(|n| self.method == "sad" && (5..=2000).contains(&n)),
                "local scaling accepts 5 to 2000 neighbours in SAD"
            );
            ensure!(
                self.combine.len() <= 16
                    && match self.method.as_str() {
                        "sad" => self.combine.is_empty(),
                        "mad" => !self.combine.is_empty(),
                        _ => self.combine.len() == 1,
                    },
                "use one SAD dataset, 2–17 MAD data sets, or two files for isomorphous and damage methods"
            );
            ensure!(
                !self.common_scale || self.scale_model == "constant",
                "use a common scale or fit relative scales"
            );
            let exact = matches!(self.method.as_str(), "mad" | "siras" | "ripas");
            ensure!(
                !exact || self.marker.is_some(),
                "specify --marker for multi-energy or derivative fits"
            );
            ensure!(
                exact || self.dispersion.is_none(),
                "--dispersion is for MAD, SIRAS or RIPAS"
            );
            ensure!(
                self.sites
                    .is_none_or(|n| self.marker.is_some() && (1..=10000).contains(&n)),
                "provide a marker and 1 to 10000 sites"
            );
            ensure!(
                self.target != "shelx" || self.sites.is_some() && self.out_dir.is_some(),
                "SHELX output needs --marker, --sites and --out-dir"
            );
            ensure!(
                self.effective_b.is_finite() && self.effective_b.abs() <= 500.,
                "invalid effective B"
            );
            if self.output_format() == "csv" && self.table.is_none() {
                self.table = Some("marker_factors".into())
            }
        } else {
            ensure!(
                self.method == "sad"
                    && self.marker.is_none()
                    && self.sites.is_none()
                    && self.dispersion.is_none()
                    && self.local_scale.is_none()
                    && self.effective_b == 0.
                    && !self.common_scale,
                "marker options require substructure"
            );
        }
        if self.normalize_sigmas || self.free_from.is_some() {
            ensure!(
                self.observations.is_none()
                    && matches!(
                        self.command.as_str(),
                        "xprep"
                            | "substructure"
                            | "prepare"
                            | "phase"
                            | "refine"
                            | "inspect"
                            | "solve"
                            | "patterson"
                            | "rotation"
                    ),
                "flag import and sigma normalization need a measured dataset"
            );
        }
        if self.merge_identical || self.expand_reflections {
            ensure!(
                self.command == "xprep" && self.friedel == "separate",
                "use xprep with separate Friedel measurements"
            );
            self.merge = true;
        }
        if self.amplitudes {
            ensure!(
                self.command == "xprep" && self.wilson_mean.is_none_or(|x| x > 0. && x.is_finite()),
                "use xprep --amplitudes with an optional positive --wilson-mean"
            );
            ensure!(
                self.table.is_some()
                    || matches!(
                        self.output_format().as_str(),
                        "text" | "plain" | "txt" | "json" | "md" | "html" | "csv" | "mtz"
                    ),
                "amplitude output uses MTZ, CSV or an analysis report"
            );
            self.merge = true;
        }
        if self.scale_model != "constant" {
            ensure!(
                self.scale_batches || !self.combine.is_empty(),
                "--scale-model requires --scale-batches or --combine"
            )
        }
        if self.reject_sigma.is_some() {
            ensure!(
                self.reject_sigma.is_some_and(|v| v >= 2. && v.is_finite())
                    && matches!(
                        self.command.as_str(),
                        "xprep" | "phase" | "prepare" | "refine" | "solve"
                    ),
                "use a cutoff >= 2 in a reflection preparation workflow"
            )
        }
        if self.command == "phase" {
            ensure!(
                self.phasing != "ariadnexl" && self.out_dir.is_none(),
                "use phase with -o model.cif, or solve with --out-dir for AriadneXL"
            )
        }
        if matches!(self.command.as_str(), "refine" | "solve") {
            ensure!(self.target == "ariadnexl", "refine and solve use AriadneXL")
        }
        if (self.command == "hydrogen" || self.h_sites.is_some()) && self.hydrogen == "input" {
            self.hydrogen = "auto".into()
        }
        if self.extinction.is_some() || self.swat.is_some() {
            ensure!(
                matches!(
                    self.command.as_str(),
                    "inspect" | "prepare" | "refine" | "solve"
                ) && self.target == "ariadnexl"
                    && self.joint_backend != "ariadnexl",
                "intensity corrections require native structural refinement"
            );
            ensure!(
                self.extinction.is_none() || self.swat.is_none(),
                "use one of --extinction and --swat"
            );
        }
        if self.solvent_factors.is_some() || self.solvent_fit.is_some() {
            ensure!(
                matches!(
                    self.command.as_str(),
                    "inspect" | "prepare" | "refine" | "solve"
                ) && !crate::basis::active(self)
                    && self.target == "ariadnexl"
                    && self.joint_backend != "ariadnexl",
                "FAB input requires native model refinement in the original setting"
            );
        }
        if self.shelx_reduction {
            ensure!(
                matches!(self.command.as_str(), "inspect" | "prepare" | "refine")
                    && self.target == "ariadnexl"
                    && !crate::basis::active(self)
                    && self.joint_backend != "ariadnexl",
                "--shelx-reduction needs native model preparation in the original setting"
            );
            ensure!(
                !self.merge && self.friedel == "separate",
                "--shelx-reduction follows MERG. Use --merge separately for inverse-variance treatment."
            );
        }
        if self.shelx_controls {
            ensure!(
                matches!(self.command.as_str(), "inspect" | "prepare" | "refine")
                    && self.target == "ariadnexl"
                    && self.joint_backend != "ariadnexl",
                "--shelx-controls needs an input model and native refinement"
            );
            ensure!(
                self.hydrogen == "input" && !crate::basis::active(self),
                "apply the supplied SHELX controls to the original sites and setting"
            );
        }
        if self.hydrogen != "input" {
            ensure!(
                matches!(
                    self.command.as_str(),
                    "hydrogen" | "inspect" | "refine" | "prepare" | "solve"
                ) && self.target == "ariadnexl",
                "hydrogen treatment needs a model or a native structure solution"
            );
            ensure!(
                self.joint_backend != "ariadnexl" && self.phasing != "ariadnexl",
                "use a native backend for explicit hydrogen treatment"
            )
        }
        if self.adp != "auto" {
            ensure!(
                matches!(
                    self.command.as_str(),
                    "inspect" | "refine" | "prepare" | "solve"
                ) && self.target == "ariadnexl",
                "--adp is an AriadneXL input option"
            )
        }
        if self.observations.is_some() {
            ensure!(
                matches!(self.command.as_str(), "inspect" | "refine")
                    && self.files.len() == 1
                    && self.hkl.is_none()
                    && self.fcf.is_none()
                    && self.hklf.is_none()
                    && self.target == "ariadnexl",
                "use a model with --observations GROUPS.json for inspect or refine"
            );
            ensure!(
                self.joint_backend != "ariadnexl"
                    && self.holdout.is_none()
                    && self.selection.is_none()
                    && self.joint_weights.is_none()
                    && !self.merge
                    && self.combine.is_empty()
                    && !self.scale_batches
                    && !self.omit_absent
                    && self.d_min.is_none()
                    && self.d_max.is_none()
                    && self.shape.is_none()
                    && self.meta.is_none()
                    && self.twin_law.is_none()
                    && !self.shelx_controls
                    && !self.shelx_reduction
                    && self.hydrogen == "input"
                    && self.adp == "auto"
                    && self.extinction.is_none()
                    && self.swat.is_none()
                    && !crate::basis::active(self),
                "use the calibrated model and supplied group roles, domains, indices and variances"
            );
        }
        if self.command == "run" {
            ensure!(
                self.files.len() == 1 && self.files[0] != "-",
                "use run with one request.json path"
            );
            ensure!(
                self.joint_backend != "ariadnexl" && self.target == "ariadnexl",
                "run uses the native request dispatcher"
            );
            ensure!(
                self.options.is_none()
                    && self.constraints.is_none()
                    && self.restraints.is_none()
                    && self.hkl.is_none()
                    && self.fcf.is_none()
                    && self.meta.is_none()
                    && self.combine.is_empty()
                    && self.hklf.is_none(),
                "use only the inputs and controls declared in the request"
            );
            ensure!(
                self.cell.is_none()
                    && self.formula.is_none()
                    && self.z.is_none()
                    && self.d_max.is_none()
                    && self.d_min.is_none()
                    && !self.omit_absent
                    && !self.merge
                    && !self.scale_batches,
                "run uses the request cell and observation set"
            );
        }
        if self.command == "compare-fits" {
            if self.files.len() == 2 && self.reference.is_none() {
                self.reference = self.files.pop()
            }
            ensure!(
                self.files.len() == 1 && self.reference.is_some() && (1..=500).contains(&self.top),
                "compare-fits TRIAL --reference BASELINE [--top 1..500]"
            );
        } else {
            ensure!(!self.show_audit, "--show-audit requires compare-fits")
        }
        if self.command == "evidence" {
            ensure!(
                self.top > 0
                    && self.top <= 500
                    && self.min_z.is_finite()
                    && self.min_z >= 0.
                    && self.group != Some(0),
                "use top 1–500, nonnegative min-z and positive group index"
            );
            ensure!(
                matches!(self.topic.as_str(), "observations" | "modes")
                    || self.group.is_none() && self.reflection.is_none() && self.min_z == 0.,
                "group, reflection and min-z require --topic observations or modes"
            );
            ensure!(
                self.topic == "covariance" || self.parameters.is_none() && self.atoms.is_none(),
                "parameters or atoms require --topic covariance"
            );
            ensure!(
                self.atoms.is_none() || self.parameters.is_none(),
                "choose atoms or parameters"
            );
        }
        if matches!(self.command.as_str(), "solve" | "refine" | "run") && self.post_check == "none"
        {
            ensure!(
                self.reference.is_none(),
                "comparison requires a post-refinement check"
            );
        }
        if self.agent {
            ensure!(self.command == "mcp", "--agent requires mcp")
        }
        if self.prewarm_cuda {
            ensure!(
                matches!(self.command.as_str(), "mcp" | "tui" | "workflow"),
                "--prewarm-cuda requires mcp, workflow or tui"
            );
            ensure!(
                cfg!(feature = "cuda"),
                "CUDA backend is not compiled. Build with --features cuda on the NVIDIA host"
            );
        }
        ensure!(
            self.start_fractions.len() <= 8
                && (self.start_fractions.is_empty() || self.strategy == "multistart"),
            "--start-fractions requires multistart, at most eight vectors"
        );
        if self.strategy != "direct" {
            ensure!(
                matches!(self.command.as_str(), "refine" | "run")
                    && self.joint_backend != "ariadnexl",
                "strategies require native joint refinement"
            );
            if self.command == "refine" {
                self.refine_fractions = true;
            }
        }
        if self.joint_weights.is_some() {
            ensure!(
                self.joint_weights.as_deref() != Some("reported")
                    || self.weight_units.as_deref().is_none_or(|v| v == "absolute"),
                "reported WGHT uses absolute units"
            );
            ensure!(
                matches!(self.command.as_str(), "refine" | "solve")
                    && self.joint_backend != "ariadnexl",
                "--joint-weights requires native refinement"
            );
            ensure!(
                self.weight_cycles.is_none_or(|v| (1..=12).contains(&v)),
                "--weight-cycles must be 1–12"
            );
        } else {
            ensure!(
                self.weight_cycles.is_none() && self.weight_units.is_none(),
                "provide --joint-weights a,b"
            )
        }
        if self.joint_backend != "auto" {
            ensure!(
                matches!(self.command.as_str(), "refine" | "solve" | "run"),
                "--joint-backend requires refine, solve or run"
            )
        }
        ensure!(
            self.holdout.unwrap_or_default() + self.selection.unwrap_or_default() < 1.,
            "selection and holdout fractions must sum to less than one"
        );
        for f in [self.holdout, self.selection].into_iter().flatten() {
            ensure!(
                f > 0.
                    && f < 1.
                    && matches!(
                        self.command.as_str(),
                        "inspect"
                            | "phase"
                            | "solve"
                            | "refine"
                            | "prepare"
                            | "xprep"
                            | "substructure"
                            | "patterson"
                            | "rotation"
                    )
                    && self.joint_backend != "ariadnexl",
                "--selection or --holdout requires a fraction in (0,1) and native inspect, xprep, prepare, phase, solve or refine"
            );
        }
        if self.command == "absorption"
            || self.shape.is_some()
            || self.mu.is_some()
            || self.rays.is_some()
            || self.integration != "analytical"
            || self.order != 16
        {
            ensure!(
                self.command == "absorption"
                    || self.shape.is_some()
                        && matches!(
                            self.command.as_str(),
                            "xprep" | "inspect" | "phase" | "prepare" | "solve" | "refine"
                        ),
                "provide --shape for correction during data preparation"
            );
            ensure!(
                self.files.len() == 1
                    && self.combine.is_empty()
                    && !crate::basis::active(self)
                    && self.d_min.is_none()
                    && self.d_max.is_none(),
                "correct a single unfiltered file in its original basis before combining, reindexing or applying resolution limits"
            );
            ensure!(
                (2..=80).contains(&self.order),
                "quadrature order must be 2–80"
            );
        }
        if self.cosines.is_some() || self.export_cosines.is_some() {
            ensure!(
                self.cosines.is_some()
                    && self.command == "xprep"
                    && (self.output_format() == "hkl" || self.out_dir.is_some()),
                "supply xprep --cosines BASIS,ORDER,FIRST and use an HKL file or output directory"
            );
            ensure!(
                self.combine.is_empty()
                    && !self.merge
                    && !self.merge_identical
                    && !self.expand_reflections
                    && self.twin_law.is_none(),
                "cosine conversion requires intact unmerged observations in a single file"
            );
        }
        if self.work_only {
            ensure!(self.command == "xprep", "--work-only requires xprep")
        }
        if let Some(law) = self.twin_law.as_ref() {
            ensure!(
                matches!(
                    self.command.as_str(),
                    "inspect" | "xprep" | "refine" | "prepare"
                ) && self.target == "ariadnexl",
                "--twin-law needs HKLF4 and inspect, xprep, prepare or refine"
            );
            ensure!(
                self.hklf != Some(5)
                    && !self.merge
                    && self.combine.is_empty()
                    && !self.scale_batches
                    && self.reject_sigma.is_none()
                    && !self.omit_absent,
                "use unmerged HKLF4 in one prescaled observation file for --twin-law"
            );
            ensure!(
                law != "reported" || self.twin_domains.is_none(),
                "reported TWIN already specifies the component count"
            );
        } else {
            ensure!(
                self.twin_domains.is_none(),
                "supply --twin-law with --twin-domains"
            )
        }
        if self.same_phase || self.refine_fractions || self.domain_fractions.is_some() {
            ensure!(
                matches!(self.command.as_str(), "inspect" | "refine" | "prepare")
                    && self.target == "ariadnexl",
                "domain fraction controls require AriadneXL prepare or refine"
            )
        }
        if self.command == "prepare" && self.target != "ariadnexl" {
            ensure!(
                self.options.is_none() && self.constraints.is_none() && self.restraints.is_none(),
                "native refinement controls require AriadneXL"
            )
        }
        if self.engine == "checkcif" {
            ensure!(
                self.reference.is_some()
                    && matches!(self.command.as_str(), "review" | "report" | "check" | "tui"),
                "provide --reference IUCR_REPORT with --engine checkcif"
            )
        }
        if self.submit || self.raw_report.is_some() {
            ensure!(
                self.command == "official",
                "use official for IUCr submission"
            )
        }
        if self.pdf {
            ensure!(
                !(matches!(self.command.as_str(), "solve" | "refine" | "run")
                    && self.post_check == "none"),
                "PDF output requires a post-refinement check"
            );
            ensure!(
                self.out_dir.is_some(),
                "use --pdf with --out-dir, or specify -o results.pdf"
            )
        }
        if self.engine == "platon"
            && !matches!(
                self.command.as_str(),
                "review" | "check" | "report" | "compare" | "tui"
            )
        {
            bail!("select a validation command for --engine platon")
        }
        Ok(())
    }
    pub fn threshold(&self) -> Option<char> {
        if let Some(x) = &self.fail_on {
            return if x == "none" { None } else { x.chars().next() };
        }
        if self.command == "check" {
            Some('B')
        } else {
            None
        }
    }
    pub fn output_format(&self) -> String {
        if self.json || self.pretty {
            return "json".into();
        }
        if let Some(f) = &self.format {
            return f.to_ascii_lowercase();
        }
        if self.table.is_some() {
            return "csv".into();
        }
        if let Some(ext) = self
            .output
            .as_ref()
            .and_then(|p| p.extension())
            .and_then(|s| s.to_str())
        {
            let fmt = ext.to_ascii_lowercase();
            if fmt == "json" && matches!(self.command.as_str(), "convert" | "hydrogen") {
                return "ariadnexl".into();
            }
            if fmt == "cif" && matches!(self.command.as_str(), "report" | "read" | "compare") {
                return "vrf".into();
            }
            if fmt != "txt" {
                return fmt;
            }
            return "text".into();
        }
        match self.command.as_str() {
            "draw" | "contour" => "svg",
            "report" | "table" => "html",
            "convert" | "phase" | "hydrogen" => "cif",
            "transform" | "newsym" if self.out_dir.is_none() => "cif",
            "powder" => "csv",
            _ => "text",
        }
        .into()
    }
    pub fn labels(&self) -> Result<Vec<&str>> {
        Ok(self
            .atoms
            .as_deref()
            .context("provide --atoms C1,C2,...")?
            .split(',')
            .map(str::trim)
            .collect())
    }
}
