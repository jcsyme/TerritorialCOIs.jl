using Pkg; 
dir_pkg = "/home/RAND.ORG/jsyme";
n_procs = 20;

Pkg.activate(dir_pkg)

include("temporary_setup.jl")
gamma, beta = (0.0001, 0.01)
weights_cur = weights_base;

##  SETUP PARALLEL ON VINCENT
# on Vincnt, ensure that term LD_LIBRARY_PATH=/home/RAND.ORG/jsyme/igraph/lib64 before starting julia
# also, when running gcc, need to call gcc -xc -fPIC igraph_lib.c -L...
addprocs(n_procs)
fp_tessellation_overlay = joinpath(dir_data, "tessellation_overlays", "oh_blocks_over_comms.csv")

dir_jl = pwd()
for w in workers()
    remotecall_fetch(
        () -> (
            !(dir_jl in LOAD_PATH) ? push!(LOAD_PATH, dir_jl) : nothing
        ), w
    )
end

for w in workers()
    remotecall_fetch(
        () -> Pkg.activate(dir_pkg), w
    )
end
pool = setup_ilm_pool();
@everywhere using iGraphCInterfacesParallel



try
    @time comm_membership = igraph_leiden_multi_parallel(
        graph, gamma, beta, igraph_c_lib; n_repetitions = 100, n_iterations = -1, vec_weights = weights_cur
    )
catch e
    @error ("error calling igraph_leiden_multi_parallel: $(e)")
end