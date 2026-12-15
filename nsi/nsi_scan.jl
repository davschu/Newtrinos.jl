# Profile (or plain likelihood scan) of one hypothesis of a setup file, fitted with a strategy at every grid point.
# Usage: julia nsi/nsi_scan.jl --setup <file> --name <n> --task profile --hypothesis <name> --objective posterior --strategy random lbfgsb [--workers N]
# Saves a Newtrinos.NewtrinosResult (key "result"). Options and output: nsi/README.md.

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using Distributions
using Distributed
using SlurmClusterManager
using DensityInterface
using BAT
using DataStructures
using MeasureBase
using ADTypes
using Newtrinos
using FileIO
using Accessors
using ArgParse
using Random
using ValueShapes
using ProgressMeter
using Dates
import Optim

include(joinpath(@__DIR__, "..", "src", "analysis", "optimizer_tests_common.jl"))

function parse_command_line()
    s = ArgParseSettings()

    @add_arg_table s begin
        "--setup"
        help = "Setup file defining the physics, experiments, priors and hypotheses (it defines setup(; ftype) -- see nsi/setups/nsi_deepcore_3y.jl for the format)"
        arg_type = String
        default = joinpath(@__DIR__, "setups", "nsi_deepcore_3y.jl")

        "--results-dir"
        help = "Output folder for the saved results (default: nsi/results/<setup name>/scan, relative to the working directory)"
        arg_type = String
        default = ""

        "--name"
        help = "Name for outputs"
        arg_type = String
        required = true

        "--task"
        help = "Task to perform: Choice of Profile, Scan"
        arg_type = String
        required = true

        "--hypothesis" # maybe change to profile-vars - would be more general - do when modifying for generic usage
        help = "Name of the hypothesis (from the setup file) to test"
        arg_type = String
        required = true

        "--objective"
        help = "What bat_findmode maximizes for the local fit: posterior (likelihood x prior, i.e. MAP -- default) or likelihood (likelihood only, via a flat prior over the same bounds -- i.e. MLE)"
        arg_type = String
        required = true

        "--grid-points"
        help = "Number of grid points for the scan/profile (1 scanned parameter: this many values; 2: round(sqrt(n)) per axis)"
        arg_type = Int
        default = 25

        "--scan-params"
        help = "The 1 or 2 parameters of the grid (one word each, e.g. --scan-params ε_eμ_abs δ_eμ); every other free parameter of the hypothesis prior is profiled. Default: the tested parameters of --hypothesis. Needed for hypotheses that test more than 2 parameters (e.g. all: all NSI parameters free)"
        arg_type = String
        nargs = '+'
        default = String[]

        "--strategy"
        help = "How the fit at every grid point is done: a chain of stages, each starting from the result of the previous one, e.g. --strategy random lbfgsb  |  --strategy smseed lbfgsb  |  --strategy mle lbfgsb  |  --strategy optim-pso:particles=50,iters=30 lbfgsb:iterations=2000  |  --strategy manual:ε_eμ_abs=0.1 lbfgsb. Stage kinds: seed (random, manual), alias (smseed = local fit with the tested parameters pinned at their null values; mle = random + local fit), global (optim-pso, optim-sa, mh-pso, mh-de, mh-abc, bbo, bbo-xnes, bbo-dxnes; stop at `evals` objective evaluations) and local (lbfgsb, optim-lbfgs, ...). Seed, alias and global stages are only allowed as the FIRST stage. A seed or alias first stage does not depend on the grid point and is computed ONCE per scan (the seed's scanned parameters are overwritten with each grid point's values); a global first stage is run at every grid point. Settings of a stage: name:key=val,key=val (see optimizer_tests.jl --list-optimizers)."
        arg_type = String
        nargs = '+'
        required = true

        "--nseeds"
        help = "Number of independent attempts of the strategy per gridpoint (for a seed first stage: number of different seeds); keeps the best point"
        arg_type = Int
        default = 1

        "--seed"
        help = "RNG seed for seed-point generation"
        arg_type = Int
        default = 1234

        "--workers"
        help = "Number of distributed workers (default: 1, no distributed)"
        arg_type = Int
        default = 1

        "--threads"
        help = "Number of threads per worker (only used when --workers > 1)"
        arg_type = Int
        default = 1

        "--resume"
        help = "Continue an interrupted profile (e.g. killed at a time limit): the partial-results folder it left (<results-dir>/<name>_profile_..._partial). Finished grid points are loaded from it, only the missing ones are fitted; all settings must be the same as in the interrupted run (--workers, --threads, --multi-node, --name and --results-dir may differ)"
        arg_type = String
        default = ""

        "--multi-node"
        help = "Spawn workers across multiple SLURM-allocated nodes (e.g. LRZ cm4_std) via SlurmClusterManager.jl instead of all on this single machine (plain addprocs(n_workers), the cm4_tiny-compatible default). Only valid when --workers > 1 AND running inside an active SLURM allocation (SLURM_JOB_ID/SLURM_JOBID and SLURM_NTASKS must be set). Worker count on multi-node is controlled by the SBATCH script's --ntasks, not by --workers directly -- --workers is only used here as a consistency check (must equal SLURM_NTASKS exactly, or this errors out before spawning anything)."
        action = :store_true
    end

    return parse_args(s)
end

args = parse_command_line()

name = args["name"]
n_workers = args["workers"]
n_threads = args["threads"]
multi_node_flag = args["multi-node"]
hypothesis_name = args["hypothesis"]
objective = args["objective"]
objective in ("posterior", "likelihood") || error("--objective must be 'posterior' or 'likelihood', got '$objective'")
strategy = args["strategy"]
strategy_tag = join((first(split(s, ':')) for s in strategy), "+")   # stage names, for the output file name

use_distributed = n_workers > 1
multi_node_flag && !use_distributed &&
    error("--multi-node requires --workers > 1 (got --workers $n_workers).")
ftype = Float64

map_func = nothing

if use_distributed
    # --multi-node: SlurmManager() reads SLURM_NTASKS itself, so --workers is only a consistency check (a mismatch fails before spawning).
    if multi_node_flag
        slurm_ntasks_str = get(ENV, "SLURM_NTASKS", nothing)
        slurm_ntasks_str === nothing &&
            error("--multi-node requires an active SLURM allocation with SLURM_NTASKS set " *
                  "(not found in ENV) -- SlurmManager() cannot be constructed outside sbatch/salloc.")
        slurm_ntasks = parse(Int, slurm_ntasks_str)
        slurm_ntasks == n_workers ||
            error("--multi-node: --workers ($n_workers) must equal the SBATCH script's " *
                  "--ntasks (SLURM_NTASKS=$slurm_ntasks) -- fix one or the other, don't let them drift.")
        addprocs(SlurmManager(); exeflags="--threads=$n_threads")
    else
        addprocs(n_workers; exeflags="--threads=$n_threads")
    end

    @everywhere args = $args

    @everywhere begin
        using Distributions
        using DensityInterface
        using BAT
        using DataStructures
        using MeasureBase
        using ADTypes
        using Newtrinos
        using Accessors
        using ValueShapes
        import Optim

        include(joinpath($(@__DIR__), "..", "src", "analysis", "optimizer_tests_common.jl"))

    end

    # every process (workers and driver) builds its own experiments and likelihood from the setup file;
    # separate @everywhere calls, so that the setup function is defined before it is called
    @everywhere include($(abspath(args["setup"])))
    @everywhere begin
        S = finalize_setup(setup(; ftype = Float64))
        experiments = S.experiments
        likelihood = Newtrinos.generate_likelihood(experiments)
    end

    map_func = pmap
else
    adsel = AutoForwardDiff()
    context = set_batcontext(ad = adsel)

    ##### CONFIGURATION (from the setup file) #####
    include(abspath(args["setup"]))
    S = finalize_setup(setup(; ftype = Float64))
    experiments = S.experiments
    likelihood = Newtrinos.generate_likelihood(experiments)
end

##### PARAMETERS, PRIORS AND HYPOTHESIS (from the setup file) #####

p = S.params
priors = S.priors
hyp = hypothesis_info(S, hypothesis_name)
cp_hyp = hyp.prior       # prior of the hypothesis under test
cp_sm = hyp.null_prior   # the same prior with the tested parameters at their null values (used by the smseed stage of --strategy)
scan_keys = isempty(args["scan-params"]) ? collect(hyp.tested) : Symbol.(args["scan-params"])
if !isempty(args["scan-params"])
    allunique(scan_keys) || error("--scan-params: a parameter is given twice: $(join(scan_keys, ", "))")
    for k in scan_keys
        haskey(cp_hyp, k) || error("--scan-params: '$k' is not a parameter of hypothesis '$hypothesis_name'")
        _is_fixed(cp_hyp[k]) && error("--scan-params: '$k' is fixed in hypothesis '$hypothesis_name', it must be free")
    end
    # null prior of the smseed stage: only the scanned parameters at their null value (0), every other free parameter stays free
    cp_sm = Newtrinos.condition(cp_hyp, Dict{Symbol, Float64}(k => 0.0 for k in scan_keys), p)
end
length(scan_keys) in (1, 2) ||
    error("hypothesis '$hypothesis_name' tests $(length(scan_keys)) parameters, but a grid needs 1 or 2: choose them with --scan-params (the others are profiled)")
results_dir = isempty(args["results-dir"]) ? joinpath("nsi/results", S.name, "scan") : args["results-dir"]
mkpath(results_dir)

##### strategy #####

nseeds = args["nseeds"]
normalize_strategy(strategy)   # checks the stage names/settings/order before any expensive work
run_date = Dates.format(Dates.today(), "ddmmyyyy")   # execution date, ends every file name

##### specify gridpoints for scan/profile #####

# grid over #grid-points total points in the space of the scanned parameters (`scan_keys`, 1 or 2, checked above)
grid_points = args["grid-points"]
n_per_dim = length(scan_keys) == 1 ? grid_points : round(Int, sqrt(grid_points)) #take sqrt for 2D scan to keep total points ~ grid_points
vars_to_scan = OrderedDict{Symbol,Int}(k => n_per_dim for k in scan_keys)
init_values, scanpoints = Newtrinos.generate_scanpoints(vars_to_scan, cp_hyp)
mesh_flat = vec(Newtrinos._generate_grid(vars_to_scan, cp_hyp)[3])  # grid points in the order of `scanpoints`

n_grid = length(scanpoints)
println("Grid built for hypothesis '$hypothesis_name': $n_grid points, scanning $(Tuple(scan_keys))")


##### run scan/profile #####

# The result is a Newtrinos.NewtrinosResult (like Newtrinos.profile / scan) with one axis per scanned parameter.
result_axes = NamedTuple{Tuple(scan_keys)}(init_values)
result_meta = Dict{String, Any}("hypothesis" => hypothesis_name, "setup" => S.name, "scan_keys" => Tuple(scan_keys), "n_grid" => n_grid,
                                "mesh_flat" => mesh_flat, "vars_to_scan" => vars_to_scan)
scan_tag = scan_keys == collect(hyp.tested) ? "" : "_" * join(scan_keys, "+")   # file names: the scanned parameters, only if they are not the hypothesis's own tested ones (e.g. `all`, scanned along several different ones)

if lowercase(args["task"]) == "profile"
    # Seed/alias first stages are computed ONCE (plan), a global first stage runs per point; every point has its own RNG (seed + index), so results do not
    # depend on scheduling. The pieces are used instead of profile_advanced so that `likelihood` stays a worker-global inside pmap (a closure would ship it).
    out_base = name * "_profile_$(hypothesis_name)$(scan_tag)_$(grid_points)points_$(strategy_tag)_nseeds$(nseeds)"
    # every fitted grid point is saved at once to the partial folder (deleted after the final save); --resume continues an interrupted profile from it
    resume = !isempty(args["resume"])
    partial_dir = abspath(resume ? args["resume"] : joinpath(results_dir, out_base * "_partial"))
    done_points = partial_init(partial_dir, partial_settings(args, args["setup"]; ignore = ["workers", "threads", "multi-node", "name", "results-dir", "resume"]);
                               resume)
    todo = [i for i in eachindex(scanpoints) if !haskey(done_points, "p$i")]
    isempty(done_points) || println("resuming from $partial_dir: $(n_grid - length(todo)) of $n_grid grid points already done")
    plan = _profile_plan(likelihood, cp_hyp, p, scanpoints, mesh_flat, scan_keys; strategy, nseeds, seed = args["seed"], objective, null_prior = cp_sm)
    t_start = time()
    recs = Vector{Any}(undef, n_grid)
    for i in eachindex(scanpoints)
        haskey(done_points, "p$i") && (recs[i] = done_points["p$i"])
    end
    if use_distributed
        @everywhere plan = $plan
        @everywhere partial_dir = $partial_dir
        new_recs = @showprogress pmap(i -> (r = _profile_point_fit(likelihood, plan, i); partial_save(partial_dir, "p$i", r); r), todo)
        for (i, r) in zip(todo, new_recs)
            recs[i] = r
        end
    else
        @showprogress Threads.@threads for i in todo
            recs[i] = _profile_point_fit(likelihood, plan, i)
            partial_save(partial_dir, "p$i", recs[i])
        end
    end
    result = _profile_result(plan, recs, time() - t_start; axes = result_axes, meta = result_meta)
    FileIO.save(joinpath(results_dir, out_base * "_$(run_date).jld2"), "result", result)
    partial_cleanup(partial_dir)   # every grid point is in the results file now

elseif lowercase(args["task"]) == "scan"
    # No optimization -- straight likelihood evaluation with every non-scanned parameter
    # frozen at its nominal value `p` (matches Newtrinos.scan's own semantics).
    result = Newtrinos.scan(likelihood, cp_hyp, vars_to_scan, p)
    merge!(result.meta, result_meta)
    FileIO.save(joinpath(results_dir, name * "_scan_$(hypothesis_name)$(scan_tag)_$(grid_points)points_$(run_date)" * ".jld2"), "result", result)
else
    error("--task must be 'Profile' or 'Scan' (case-insensitive), got '$(args["task"])'")
end

