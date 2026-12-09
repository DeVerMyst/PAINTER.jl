###################################################################################
# Antony Schutz 2015, ANR - POLCA - 2016
# updated Antony Schutz 2026
###################################################################################
# Pre calculus, MATRIX Inversion - Method involving orthogonal matrices
# ---------------------------------------------------------------------------------
"""
    invmat_par(F3D::Array, rho_y::Real, eta::Real, nw::Int) -> Vector

Precompute per-wavelength inverse matrices `inv((rho_y / eta) * F * F' + I)` of
size `nb × nb` in parallel via `pmap` (Step IV of PAINTER ADMM).
"""
function invmat_par(F3D::Array,rho_y::Real,eta::Real,nw::Int)
    mat2inv = [(F3D[n], (rho_y / eta)) for n in 1:nw ]
    M = pmap(toinv, mat2inv)
    return M
end
# ---------------------------------------------------------------------------------
"""
    toinv(mat2inv)

Worker helper computing `inv(mat2inv[2] * mat2inv[1] * mat2inv[1]' + I)` for a
single spectral channel in [`invmat_par`](@ref).
"""
function toinv(mat2inv)
   n = size(mat2inv[1], 1)
   return inv((mat2inv[2] * mat2inv[1] * mat2inv[1]') + sparse(I, n, n))
end
# ---------------------------------------------------------------------------------
# Von Mises Weight estimation
# ---------------------------------------------------------------------------------
"""
    ItKappa(K::Array{Float64,1}; pre = 1e-9) -> Vector{Float64}

Estimate Von Mises concentration parameters `kappa` from phase variances `K` by
solving `1 - I_1(kappa) / I_0(kappa) ≈ K / pi` via iterative grid refinement
([`IterInKappa`](@ref)).
"""
function ItKappa(K::Array{Float64,1};pre=1e-9)
   costK(Km,kn) = abs2( Km - (1 - besseli.(1,kn)./besseli.(0,kn) ) )
    NK = length(K)
    est = zeros(NK)
    varK = K ./ pi
    for m in 1:NK
        k,i = IterInKappa(costK,varK[m],0.0,500.0)
        it = 0
        while (sqrt(costK(varK[m],k[i]))>pre)&&(it<10)
            it+=1
            k,i = IterInKappa(costK,varK[m],k[max(i-1,1)],k[min(i+1,length(k))],N=100)
        end
        est[m] = k[i]
    end
    return est
end
"""
    IterInKappa(cost::Function, K::Float64, a::Float64, b::Float64; N = 1000) -> (Kappa, idx)

Evaluate `cost(K, kappa)` on an `N`-point grid over `[a, b]` and return the grid
and index of its minimum.
"""
function IterInKappa(cost::Function, K::Float64,a::Float64,b::Float64;N=1000)

    Kappa = collect(range(a, b, length=N))
    est = 0.0
    tmp = zeros(N)
    for n in 1 : N
        tmp[n] = cost(K,Kappa[n])
    end
    return Kappa, argmin(tmp)
end

# ---------------------------------------------------------------------------------
# Phases To Phases difference Matrix
# ---------------------------------------------------------------------------------
# Method 1
"""
    phasetophasediff(Closure_index::Matrix, nw::Integer, nb::Integer, T3::Integer, DP::Integer, dptype::String, dpprm::Integer) -> SparseMatrixCSC

Build the sparse linear operator `H` mapping visibility phases to phase
differences (closure phases when `T3 == 1` and/or differential phases when
`DP == 1`) according to `dptype` (`"all"`, `"ref"`, `"diag"`, `"frame"`,
`"sliding"`, or `"phase"`) and parameter `dpprm`.
"""
function phasetophasediff(Closure_index::Matrix,nw::Integer,nb::Integer,T3::Integer,DP::Integer,dptype::String,dpprm::Integer)
    nbnw = (nb * nw)
    if(T3 == 1)
      NT3 = size(Closure_index, 1)
      rowt = repeat(collect(1:(NT3 * nw)), inner = [3])
      colt = repeat(vec(Closure_index'), outer = [nw]) + repeat(collect(0:(nw - 1)) * nb, inner = [3 * NT3])
      Valuet = repeat([1, 1, -1], outer=[NT3 * nw])
    end

# Differential phase to phase matrix
# defined as in equation 19 of PAINTER [1], 7 of [0]
# rank = Nbas*(Nwvl-1)
    if(DP == 1)
      if dptype == "all"
          # rank = Nbas*( Nwvl - 1 )
          HDP = alldp(nb, nw)
      elseif dptype == "ref"
          # rank = Nbas*( Nwvl - 1 )
          # dpprm is the reference channel
          HDP = alldpref(nb, nw, dpprm)
      elseif dptype == "diag"
          # rank = Nbas*( Nwvl - 1 )
          HDP = diagdp(nb, nw)
      elseif dptype == "frame"
          # rank = Nbas*floor( Nwvl - Nwvl/horizon )
          # dpprm is the horizon size of window
          HDP = framedp(nb, nw, dpprm)
      elseif dptype == "sliding"
          # rank = Nbas*( Nwvl - 1 )
          # dpprm is the horizon size of window
          HDP = slidingdp(nb, nw, dpprm)
      elseif dptype == "phase"
          # rank = Nbas*Nwvl (full)
          HDP = nodp(nb, nw)
      else
          error("wrong choice for Differential Phase to Phase Matrix: all (default), frame, ref, diag, sliding or 'phase' ")
      end
    end

# phase difference to phase matrix
# defined as in equation 20 of PAINTER [1], 6 of [0]
    if((T3 == 1)&&(DP == 0))
      HT3 = sparse(rowt, colt, Valuet, (NT3 * nw), nbnw)
      return HT3

    elseif((T3 == 0)&&(DP == 1))
      return HDP

    elseif((T3 == 1)&&(DP == 1))
      HT3 = sparse(rowt, colt, Valuet, NT3 * nw, nbnw)
      H = vcat(HT3, HDP)
      return H
    end
end
"""
    alldp(nb::Int64, nw::Int64) -> SparseMatrixCSC

Build the differential-phase matrix referencing all channels against wavelength 1.
"""
function alldp(nb::Int64,nw::Int64)
    nbnw = (nb * nw)
    rowb = repeat(collect(1:(nb * (nw - 1))), inner = [2])
    colb = vec(vcat(repeat(collect(1:nb)', 1, (nw-1)),collect((nb + 1):nbnw)'))
    Valueb = repeat(vcat(1,-1), outer=[nb*(nw-1)])
    HDP = sparse(rowb, colb, Valueb, nb * (nw-1), nbnw)
    return HDP
end
"""
    nodp(nb::Int64, nw::Int64) -> SparseMatrixCSC

Return the identity sparse matrix of size `(nb * nw) × (nb * nw)` for direct
complex visibility phase fitting (`dptype = "phase"`).
"""
function nodp(nb::Int64,nw::Int64)
    nbnw = (nb * nw)
    HDP = sparse(I, nbnw, nbnw)
    return HDP
end
"""
    alldpref(nb::Int64, nw::Int64, lambdaref::Int64) -> SparseMatrixCSC

Build the differential-phase matrix referencing all channels against channel `lambdaref`.
"""
function alldpref(nb::Int64,nw::Int64,lambdaref::Int64)
    tmp = (lambdaref-1)*nb .+ collect(1:nb)'
    nbnw = (nb * nw)
    rowb = repeat(collect(1:(nb * (nw - 1))), inner = [2])

    colb = vec( vcat( repeat(tmp, 1, nw - 1), hcat( collect( 1:(tmp[1] - 1) )', collect( (1 + tmp[end]):nbnw )' ) ))
    Valueb = repeat(vcat(1,-1), outer=[nb*(nw-1)])
    HDP = sparse(rowb, colb, Valueb, nb * (nw-1), nbnw)
   return HDP
end
"""
    diagdp(nb::Int64, nw::Int64) -> SparseMatrixCSC

Build the differential-phase matrix of consecutive channel differences (`n` vs `n + 1`).
"""
function diagdp(nb::Int64,nw::Int64)
    nbnw = (nb * nw)
    tmp = collect(1:(nb * (nw - 1)))
    rowb = vcat(tmp,tmp)
    colb = vcat(tmp,collect((nb + 1):nbnw))
    Valueb = repeat(vcat(1,-1), inner=[nb*(nw-1)])
    HDP = sparse(rowb, colb, Valueb, nb * (nw-1), nbnw)
    return HDP
end

"""
    framedp(nb::Int64, nw::Int64, horiz::Int64) -> SparseMatrixCSC

Build the differential-phase matrix over non-overlapping spectral windows of size `horiz`.
"""
function framedp(nb::Int64,nw::Int64,horiz::Int64)
    horiz = horiz-1;
    nbloc   = floor(nw/(horiz+1));
    rowb    = Int64[]
    Colb    = Int64[]
    Valueb  = Int64[]
    for n   in 1:nbloc
        rowbtm = (n-1)*nb*(horiz) .+ repeat(collect(1:(nb * horiz)), inner = [2])
        Colbtm = (n-1)*nb*(horiz+1) .+ vcat( repeat(collect(1:nb)',1,horiz), collect(nb+1:nb*(horiz+1))' )
        Valuebtm = repeat(vcat(1,-1),nb*horiz,1)
        rowb    = vcat(rowb, round.(Int,rowbtm))
        Colb    = vcat(Colb, vec(round.(Int,Colbtm)))
        Valueb  = vcat(Valueb, vec(round.(Int,Valuebtm)))
    end
    # % rest
    horiz2  = round(Int, (nb*nw-maximum( vec(Colb) ))/nb-1 )
    if horiz2>0
        rowbtm  = round(Int, maximum( vec(rowb) )) .+ repeat(collect(1:(nb * horiz2)), inner = [2])
        Colbtm  = round(Int, maximum( vec(Colb) )) .+ vcat( repeat(collect(1:nb)',1,horiz2), collect(nb+1:nb*(horiz2+1))' )
        Valuebtm = repeat(vcat(1,-1),nb*horiz2,1)
        rowb    = vcat(rowb, rowbtm)
        Colb    = vcat(Colb, vec(Colbtm))
        Valueb  = vcat(Valueb, vec(Valuebtm))
    end
    H       = sparse(rowb, Colb, Valueb, maximum(rowb),nb*nw)
    return H
end

"""
    slidingdp(nb::Int64, nw::Int64, horiz::Int64) -> SparseMatrixCSC

Build the differential-phase matrix over sliding spectral windows of size `horiz` with overlap 1.
"""
function slidingdp(nb::Int64,nw::Int64,horiz::Int64)
    horiz = horiz-1;
    nbnw = (nb * nw)
    row1 = repeat(collect(1:(nb*horiz)), inner = [2])
    col1 = vec(vcat(repeat(collect(1:nb)', 1, horiz),collect((nb + 1):(nb*(horiz+1)))'))
    value1 = repeat(vcat(1,-1), outer=[nb*horiz])

    row2    = Int64[]
    col2    = Int64[]
    value2  = Int64[]

    vnb = collect(1:nb)
    for n   in 1:(nw-1-horiz)
        rowbtm = (n-1)*nb .+ maximum(row1) .+ repeat(vnb, inner = [2])
        colbtm = vcat(n*nb .+ vnb' , (n-1)*nb .+ maximum(col1) .+ vnb')
        valuebtm = repeat(vcat(1,-1),nb,1)
        row2 = vcat(row2, round.(Int,rowbtm))
        col2 = vcat(col2, vec(round.(Int,colbtm)))
        value2 = vcat(value2, vec(round.(Int,valuebtm)))
    end

    row = vcat(row1, row2)
    col = vcat(col1, vec(col2))
    value = vcat(value1, vec(value2))
    H = sparse(row, col, value, nb*(nw-1), nb*nw)
    return H
end

###################################################################################
# Tools for NUFFT
# ---------------------------------------------------------------------------------
"""
    planarray_par(tab_u::Array, tab_v::Array, nx::Int, nw::Int) -> Vector

Create an array of `nw` 2D `NFFTPlan` objects (one per wavelength) in parallel
from scaled spatial frequency tables `tab_u` and `tab_v`.
"""
function planarray_par(tab_u::Array,tab_v::Array,nx::Int,nw::Int)
    Mtmp = [( Matrix(hcat(tab_u[:,n] / nx, tab_v[:,n] / nx)'), nx) for n in 1:nw]
    return pmap(toplan, Mtmp)
end
# ---------------------------------------------------------------------------------
"""
    toplan(Mtmp) -> NFFTPlan

Worker helper creating a 2D `NFFTPlan` with frequency nodes safely clamped to
`[-0.499999, 0.499999]` for NFFT v0.14+ compatibility.
"""
function toplan(Mtmp)
    k = clamp.(Matrix(Mtmp[1]), -0.499999, 0.499999)
    NFFTPlan(k, (Mtmp[2], Mtmp[2]))
end

###################################################################################
# Matrices involved in data model
# ---------------------------------------------------------------------------------
# Non Uniform Discrete Fourier Matrices for Polychromatic data
# ---------------------------------------------------------------------------------
"""
    nudft3d_par(tab_u::Array, tab_v::Array, nb::Int, nx::Int, nw::Int) -> Vector

Build a list of `nw` non-uniform discrete Fourier transform matrices (each of
size `nb × nx^2`) in parallel across wavelengths (Eq. 3 of PAINTER).
"""
function nudft3d_par(tab_u::Array,tab_v::Array,nb::Int,nx::Int,nw::Int)
    if(nx < 1)
        error("nudft3d:Image size must be positive")
    end
    nfu = length(tab_u)
    nfv = length(tab_v)

    if((nfu == nfv)&&(nfu > 0)&&(nfv > 0))

# test if U and V have same size and have same number of wavelength, otherwise PB
        if(size(tab_u,2) == size(tab_v,2))
            UVMAT = [(tab_u[:, n], tab_v[:, n], nx, nb) for n in 1:nw ]
	          F3D = pmap(non_uniform_dft_par, UVMAT)
            return F3D

        else
            error("nudft3d: U ad V vectors have not of same number of wavelength")
        end

    else
        error("nudft3d: U ad V vectors are not of same size")
    end
end
# ---------------------------------------------------------------------------------
"""
    non_uniform_dft_par(UVMAT) -> Matrix{ComplexF64}

Worker helper constructing the `nb × nx^2` non-uniform DFT matrix for one
wavelength from `UVMAT = (u, v, nx, nb)`.
"""
function non_uniform_dft_par(UVMAT)
    k1  	= repeat(collect((-UVMAT[3] / 2):(-1 + (UVMAT[3] / 2))), 1, UVMAT[3])
    k1m 	= repeat((vec(k1 )' / UVMAT[3]), UVMAT[4], 1)
    k2m 	= repeat((vec(k1')' / UVMAT[3]), UVMAT[4], 1)
    um 		= repeat(vec(UVMAT[1]), 1, (UVMAT[3] * UVMAT[3]))
    vm 		= repeat(vec(UVMAT[2]), 1, (UVMAT[3] * UVMAT[3]))
    return exp.(-2 * im * pi * ((k1m .* um) + (k2m .* vm) )) ./ UVMAT[3]
end

