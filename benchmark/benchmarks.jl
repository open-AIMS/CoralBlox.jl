# Benchmarks for AirspeedVelocity.jl (https://github.com/MilesCranmer/AirspeedVelocity.jl).
#
# Run locally with `benchpkg` from the package root, e.g.
#   benchpkg --rev=main,dirty
#
# Everything here is deterministic (no RNG) so that revisions are compared on identical
# inputs. Each benchmark operates on a batch of N_LOCATIONS independent sets of functional
# groups, mirroring how a host model (e.g. ADRIA.jl) calls CoralBlox once per location.
# A single location is too fast to time reliably on its own.
#
# States are first run forward for WARMUP_STEPS timesteps so that each size class holds
# many blocks, as in a long simulation. The benchmarked state is rebuilt from a pristine copy
# for every sample (`setup` + `evals=1`) because `timestep!` and `apply_mortality!` mutate.

using BenchmarkTools
using CoralBlox
using CoralBlox: FunctionalGroup, timestep!, coral_cover, apply_mortality!

const SUITE = BenchmarkGroup()

const N_LOCATIONS = 50
const N_GROUPS = 5
const WARMUP_STEPS = 60
const BENCH_STEPS = 5

# 6 size classes + terminal class per functional group
const BIN_EDGES = [
    0.0 0.02 0.05 0.1 0.25 0.5 1.0
    0.0 0.02 0.05 0.1 0.25 0.5 1.0
    0.0 0.02 0.05 0.1 0.25 0.5 1.0
    0.0 0.02 0.05 0.1 0.25 0.5 1.0
    0.0 0.02 0.05 0.1 0.25 0.5 1.0
]
const N_BINS = size(BIN_EDGES, 2) - 1

# Smooth, deterministic stand-ins for random draws in [0, 1)
_u(i, j, k) = 0.5 + 0.5 * sin(12.9898 * i + 78.233 * j + 37.719 * k)

function make_rates(loc::Int)
    # Per-location growth (diameter change per step) and survival rates
    growth = [
        (0.01 + 0.02 * (c / N_BINS)) * (0.5 + _u(loc, g, c)) for g in 1:N_GROUPS,
        c in 1:N_BINS
    ]
    growth[:, end] .= 0.0  # terminal class does not grow
    survival = [0.7 + 0.29 * _u(loc, g, 100 + c) for g in 1:N_GROUPS, c in 1:N_BINS]
    return growth, survival
end

function make_location(loc::Int)
    cover = [0.001 * (1 + _u(loc, g, c)) for g in 1:N_GROUPS, c in 1:N_BINS]
    groups = FunctionalGroup.(
        eachrow(BIN_EDGES[:, 1:(end - 1)]), eachrow(BIN_EDGES[:, 2:end]), eachrow(cover)
    )
    growth, survival = make_rates(loc)
    return groups, growth, survival
end

function recruits_at(loc::Int, step::Int)
    return [1e-4 * (0.5 + _u(loc, g, 200 + step)) for g in 1:N_GROUPS]
end

function make_state()
    groups = Vector{Vector{FunctionalGroup}}(undef, N_LOCATIONS)
    growth = Vector{Matrix{Float64}}(undef, N_LOCATIONS)
    survival = Vector{Matrix{Float64}}(undef, N_LOCATIONS)
    for loc in 1:N_LOCATIONS
        groups[loc], growth[loc], survival[loc] = make_location(loc)
        for step in 1:WARMUP_STEPS
            timestep!(groups[loc], recruits_at(loc, step), growth[loc], survival[loc])
        end
    end
    return groups, growth, survival
end

# Built once; every sample works on a deep copy of `groups`.
const WARM_GROUPS, GROWTH, SURVIVAL = make_state()
const RECRUITS = [[recruits_at(loc, WARMUP_STEPS + s) for loc in 1:N_LOCATIONS] for s in 1:BENCH_STEPS]
const C_COVER = zeros(N_GROUPS, N_BINS)

function run_timesteps!(groups)
    for s in 1:BENCH_STEPS, loc in 1:N_LOCATIONS
        timestep!(groups[loc], RECRUITS[s][loc], GROWTH[loc], SURVIVAL[loc])
    end
    return nothing
end

function run_mortality!(groups)
    for loc in 1:N_LOCATIONS
        apply_mortality!(groups[loc], SURVIVAL[loc])
    end
    return nothing
end

function run_coral_cover!(groups, out)
    for loc in 1:N_LOCATIONS
        coral_cover(groups[loc], @view(out[:, :]))
    end
    return nothing
end

SUITE["timestep!"] = @benchmarkable run_timesteps!(g) setup = (g = deepcopy($WARM_GROUPS)) evals = 1

SUITE["apply_mortality!"] = @benchmarkable run_mortality!(g) setup = (g = deepcopy($WARM_GROUPS)) evals = 1

# Read-only, so the warm state can be used directly
SUITE["coral_cover"] = @benchmarkable run_coral_cover!($WARM_GROUPS, $C_COVER)
