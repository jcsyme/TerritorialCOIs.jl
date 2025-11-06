#module iGraphCInterfacesParallel
#=
using Distributed
using SharedArrays

using iGraphCInterfaces
using SupportFunctions


export check_ilm_worker
export setup_ilm_pool
=#

##########################
#    DEFINE FUNCTIONS    #
##########################

"""
```
check_ilm_worker(
    w::Int64
)::Int64
```

Check worker `w` for use in `igraph_leiden_multi_parallel()`. Returns 0 if the
    worker can run `igraph_leiden_multi_parallel()`.
"""
function check_ilm_worker(
    w::Int64
)::Int64

    error = !(w in workers())

    # check support functions
    try
        remotecall_fetch(() -> isa(SupportFunctions, Module), w)
    catch
        error = true
    end

    # check igraph functions
    try
        remotecall_fetch(() -> isa(iGraphCInterfaces, Module), w)
    catch
        error = true
    end

    # return
    return Int64(error)
end



"""
Setup workers for use with `igraph_leiden_multi_parallel()`.

*NOTE* Default behavior closes existing worker processes that are running under
    Distributed.

# Constructs

```
function setup_ilm_pool(;
    close_existing::Bool = true,
    dir_jl::String = pwd(),
    n_procs::Int64 = Int64(ceil(Sys.CPU_THREADS/2))
)::Union{WorkerPool, Nothing}
```


# Notes

- use addprocs(n_procs) to set up worker processes before calling
    `setup_ilm_pool()`
- The workers must be prepared to receive custom modules. To do this, run the
    following code before calling `setup_ilm_pool()`

###  Example

```
dir_jl = pwd()
!(dir_jl in LOAD_PATH) ? push!(LOAD_PATH, dir_jl)

using ... # other modules here
using iGraphCInterfacesParallel

addprocs(6)
for w in workers()
    remotecall_fetch(
        () -> (
            !(dir_jl in LOAD_PATH) ? push!(LOAD_PATH, dir_jl) : nothing
        ), w
    )
end

pool = setup_ilm_pool()

```

"""
function setup_ilm_pool(
)::Union{WorkerPool, Nothing}

    # check pool workers, export modules if they are not present
    workers_pool = [x for x in workers()]
    export_modules = Bool(maximum([check_ilm_worker(w) for w in workers_pool]))

    if export_modules
        # NOTE: workers must have load path passed
        # load modules on each worker in the Distributed module
        # see https://stackoverflow.com/questions/47685536/how-do-you-load-a-module-everywhere-inside-a-function-in-julia
        @info "Exporting module SupportFunctions to workers"
        eval(macroexpand(Distributed, quote @everywhere using SupportFunctions end))
        @info "Exporting iGraphCInterfaces"
        eval(macroexpand(Distributed, quote @everywhere using iGraphCInterfaces end))
    end

    pool = WorkerPool(workers())

    return pool
end



#end
