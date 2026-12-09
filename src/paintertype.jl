###################################################################################
# Antony Schutz 2015, ANR - POLCA - 2016
# updated Antony Schutz 2026
###################################################################################
## Data Type
###################################################################################
# PAINTER Data Type
#
# Structure containing all user data and oifits data
# OIDATA::PAINTER_Input
#
###################################################################################
# Initialise structure with nothing
###################################################################################
"""
    PAINTER_Input

Mutable structure holding all user configuration parameters and extracted OIFITS
interferometric observables (`U`, `V`, `P`, `W`, `T3`, `T3err`, `DP`, `DPerr`,
`Xi`, `K`, `wvl`, `nb`, `nw`, `nx`, `FOV`, ADMM weights, `mask3D`, `xinit3D`,
`Wvlt`, `PlotFct`, `gpu`, etc.).

Returned as the first element `OIDATA` of [`painter`](@ref).
"""
mutable struct PAINTER_Input
    PlotFct::Function               # user defined plot function
    Folder::String             # Folder of OIFITS/FITS Files
    FilesName::Array{String}   # name of the files present in Folder
    indfile::Array{Int,1}           # index of file used
    indwvl::Array{Int,1}            # index of wavelength used
    wvl::Array{Float64}             # mean value of anayzed wavelength
    U::Array{Float64}               # U spatial frequencies
    V::Array{Float64}               # V spatial frequencies
    P::Array{Float64}               # Matrix of V2
    W::Array{Float64}               # Matrix of V2err
    Xi::Dict                        # Dictionary of Vector of phases difference
    K::Dict                         # Dictionary of Vector of phases difference error
    Closure_index::Array{Int}       # index of phases closure
    nb::Int                         # number of bases (spatiale frequencies per wavelength)
    nw::Int                         # number of wavelength
    nx::Int                         # side size of image in pixels
    FOV::Real                       # Field Of View in arcsecond
    lambda_spat::Real               # From here to end: admm variables
    lambda_spec::Real
    lambda_L1::Real
    rho_y::Real

    rho_y_gamma::Real
    rho_y_xi::Real

    rho_spat::Real
    rho_spec::Real
    rho_ps::Real
    alpha::Real
    beta::Real
    eps1::Real
    eps2::Real
    epsilon::Real
    mask3D::Array                   # support constraint array
    xinit3D::Array                  # initial estimate array
    Wvlt::Array                     # list of wavelets basis
    T3::Array{Float64}              # Matrix of phases closure
    T3err::Array{Float64}           # Matrix of phases closure error
    DP::Array{Float64}              # Matrix of Differential phases
    DPerr::Array{Float64}           # Matrix of Differential phases error
    isDP::Int                       # To know if there is DP in data
    dptype::String                  # way to construct diff phases
    dpprm::Int                      # horizon for sliding dp or index of reference
    baseNb::Dict
    orderedCluster::Dict
    flux::Array
    norm::Real
    gpu::Any                        # GPU hardware acceleration option (false, true, "auto", :cuda, :metal, :rocm)
    # Kbefore::Dict
end
# Structure containing all data which are modified during admm
# PDATA::PAINTER_Data
"""
    PAINTER_Data

Mutable structure storing all arrays and diagnostic quantities updated during
ADMM iterations:

- `x`: Reconstructed 3D image cube (`nx × nx × nw`).
- `w`: Positivity and support-constrained 3D cube (`nx × nx × nw`).
- `Fx`: Non-uniform Fourier transform of `x` (`nb × nw`).
- `plan`, `F3D`, `H`, `M`: Precomputed NFFT plans, NUDFT matrices, phase-difference operators, and inverse operators.
- `z`, `v`, `r`, `yc`, `y_v2`, `y_phi`: Auxiliary ADMM variables.
- `tau_s`, `tau_w`, `tau_v`, `tau_r`, `tau_xc`, `tau_pwc`, `tau_xic`: ADMM Lagrange multipliers.
- `crit1`, `crit2`: History of primal and dual residuals.
- `ind`: Current iteration counter.

Returned as the second element `PDATA` of [`painter`](@ref).
"""
mutable struct PAINTER_Data
    eta::Real
    plan::Array
    F3D::Array
    H::Dict
    M::Array
    x::Array
    z::Array
    tau_s::Array
    w::Array
    v::Array
    r::Array
    tau_w::Array
    tau_v::Array
    tau_r::Array
    Fx::Array
    tau_xc::Array
    tau_pwc::Array
    tau_xic::Array
    yc::Array
    y_v2::Array
    y_phi::Array
    crit1::Array
    crit2::Array
    ind::Int
    CountPlot::Int
    count::Int

end

"""
    painterinputinit() -> PAINTER_Input

Allocate and return an empty default-initialized [`PAINTER_Input`](@ref) structure.
"""
function painterinputinit()
    return PAINTER_Input( painterplotfct, "", String[], Int[], Int[], Float64[], Float64[], Float64[], Float64[]
                         , Float64[], Dict(), Dict(), Int[], 0, 0, 0, 0.0, 0.0, 0.0, 0.0, 0.0
                         , 0.0, 0.0
                         , 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, [], [], []
                         , Float64[], Float64[], Float64[], Float64[], 0, "", 0, Dict(), Dict(),[],0.0, false)
end
"""
    painterdatainit() -> PAINTER_Data

Allocate and return an empty default-initialized [`PAINTER_Data`](@ref) structure.
"""
function painterdatainit()

  return PAINTER_Data(0.0, [], [], Dict(), [], [], [], [], [], []
                      , [], [], [], [], [], [], [], [], [], []
                      , [], Float64[], Float64[], 0, 0, 1)
end

