###################################################################################
# Antony Schutz 2015, ANR - POLCA - 2016
# updated Antony Schutz 2026
###################################################################################
# OIFITS RELATED - Read files, create quantities of interest
###################################################################################

# path: read OIFITS data from files included in folder OIDATA.Folder
# OIDATA: structure containing all OIDATA and users informations
# indfile: restrict the number of files (as listed by dir() or ls() )
# ex: indfile = [1 3 5] will only read information from the 1st, the 3rd and the 5th file
# if empty read all the files
# indwvl: restrict the analyzed wavelengths restricted by index, ex:
# indwvl=1:20 --- indwvl= [1 5 7] --- indwvl = 1:5:20
#
# - - - - - - - - - - - - - - - - - - - restreindre les longueurs d'ondes par des valeurs en metre
#
"""
    readoifits(OIDATA::PAINTER_Input, indfile = [], indwvl = []) -> PAINTER_Input

Read `.fits` and `.oifits` files in `OIDATA.Folder` (optionally restricted to
file indices `indfile` and wavelength indices `indwvl`), populate spatial
frequencies, squared visibilities, closure phases, differential phases, and
build independent closure phase clusters via [`independentT3data`](@ref).
"""
function readoifits(OIDATA::PAINTER_Input,indfile=[],indwvl=[])

# Check for DP and T3 must be in data at least
    OIDATA.isDP = !(length(indwvl)==1)
    indwvl = collect(indwvl)
# Read Directory
    Folder    = OIDATA.Folder
    CDir      = readdir(Folder)

# check files fits and oifits
    fits      = filter(x -> occursin(r"\.fits$", x), CDir)
    oifits    = filter(x -> occursin(r"\.oifits$", x), CDir)

    CDir      = vcat(fits,oifits)
    NbFiles   = length(CDir)

    if NbFiles == 0
      error("No fits or oifits files in folder: $Folder")
    end

# files reduction, only files indexed by "indfile" are read
    if isempty(indfile)
        indfile = 1:NbFiles
    end
    OIDATA.indwvl = indwvl

# temporary variable for closure index
    LT3           = 0
    LFil          = 0
# loop on files
# Extract Data from OIFITS or FITS Files

    for n in indfile
        name = string(Folder, "/", CDir[n])
        println(name)
        master = OIFITS.OIDataSet(name)
# # # OI wavelength
        nw = 0
        for db in master.instr
            nw = length(db.eff_wave)
        end
# Variables initialization
        if n == minimum(indfile)
            if isempty(OIDATA.indwvl)
                OIDATA.indwvl = collect(1:nw)
            end
# Initialisation of "empty" array
            OIDATA.Closure_index = Matrix{Int}(undef, 0, 3)
            OIDATA.U = Matrix{Float64}(undef, 0, nw)
            OIDATA.V = Matrix{Float64}(undef, 0, nw)
            OIDATA.P = Matrix{Float64}(undef, 0, nw)
            OIDATA.W = Matrix{Float64}(undef, 0, nw)
            OIDATA.T3 = Matrix{Float64}(undef, 0, nw)
            OIDATA.T3err = Matrix{Float64}(undef, 0, nw)
            OIDATA.DP = Matrix{Float64}(undef, 0, nw)
            OIDATA.DPerr = Matrix{Float64}(undef, 0, nw)
            OIDATA.wvl = Matrix{Float64}(undef, 0, nw)
        end


# # # OI wavelength
        for db in master.instr
            OIDATA.wvl = vcat(OIDATA.wvl, db.eff_wave')
        end
# # # OI VIS
        if OIDATA.isDP == 1
            if isempty(master.vis)
                println("OI_VIS field is missing, PAINTER needs differential visibilities")
                println(" --- will try to work only with closure phases ")
                OIDATA.isDP = 0
            else

                for dbvis1 in master.vis
                    OIDATA.DP = vcat(OIDATA.DP, dbvis1.visphi')
                    OIDATA.DPerr = vcat(OIDATA.DPerr, dbvis1.visphierr')
                end
            end
        end

# # OI VIS 2
        if isempty(master.vis2)
            error("OI_VIS2 field is missing, PAINTER needs squared visibilities")

        else
            U_v21 = Float64[]

            for dbvis2 in master.vis2
                U,V  = spatialfrequencies(dbvis2.ucoord, dbvis2.vcoord, master.instr[1].eff_wave)
                U_v21 = vcat(U_v21, dbvis2.ucoord) # for closure index
                OIDATA.U = vcat(OIDATA.U, U)
                OIDATA.V = vcat(OIDATA.V, V)
                OIDATA.P = vcat(OIDATA.P, dbvis2.vis2data')
                OIDATA.W = vcat(OIDATA.W, dbvis2.vis2err')
            end
        end

# # OI T3
        if isempty(master.t3)
            error("OI_T3 field is missing, PAINTER needs closure phases")

        else
            U_t31 = Float64[]
            U_t32 = Float64[]
            for dbvis3 in master.t3
                OIDATA.T3 = vcat(OIDATA.T3, dbvis3.t3phi')
                OIDATA.T3err = vcat(OIDATA.T3err, dbvis3.t3phierr')
# Closure index
                U_t31 = dbvis3.u1coord
                U_t32 = dbvis3.u2coord
                (OIDATA.Closure_index, LT3, LFil) = findclosureindex(U_v21, U_t31, U_t32, OIDATA.Closure_index, LT3, LFil)
            end
        end
    end


## FINAL OUTPUT - Wavelength reduction
    unitconvert = pi / 180
    OIDATA.FilesName = CDir
    OIDATA.indfile = indfile
    OIDATA.U = OIDATA.U[:, OIDATA.indwvl]
    OIDATA.V = OIDATA.V[:, OIDATA.indwvl]
    OIDATA.P = OIDATA.P[:, OIDATA.indwvl]
    OIDATA.W = OIDATA.W[:, OIDATA.indwvl]

    OIDATA.T3 = OIDATA.T3[:, OIDATA.indwvl] * unitconvert
    OIDATA.T3err = OIDATA.T3err[:, OIDATA.indwvl] * unitconvert
    if OIDATA.isDP == 1
        OIDATA.DP = OIDATA.DP[:, OIDATA.indwvl] * unitconvert
        OIDATA.DPerr = OIDATA.DPerr[:, OIDATA.indwvl] * unitconvert
    end
    OIDATA.wvl = vec(mean(OIDATA.wvl[:, OIDATA.indwvl], dims=1))

# # compute Differential Phases as needed for PAINTER and adjust angle unit
    OIDATA.nb = size(OIDATA.U, 1)
    OIDATA.nw = size(OIDATA.U, 2)

# # Create cluster of independent CLosure Phases and associated
    OIDATA = independentT3data(OIDATA)

    return OIDATA
end

"""
    independentT3data(OIDATA::PAINTER_Input) -> PAINTER_Input

Partition closure phases into independent connected baseline clusters and
populate `OIDATA.Xi`, `OIDATA.K`, `OIDATA.baseNb`, and `OIDATA.orderedCluster`.
"""
function independentT3data(OIDATA::PAINTER_Input)
  Closure_index = OIDATA.Closure_index
  Cluster = independentT3(Closure_index)
  baseNb = basesincluster(Cluster)
  orderedCluster = makeclusterordered(Cluster,baseNb)
  rowt3 = t3row(Closure_index,Cluster)
  Nt3indep = length(baseNb)
  Xi = Dict()
  K = Dict()
  H = Dict()
  for n in 1:Nt3indep
      T3 = OIDATA.T3[rowt3[n],:]
      T3err = OIDATA.T3err[rowt3[n],:]
      if OIDATA.isDP == 1
          HDP = phasetophasediff(orderedCluster[n], OIDATA.nw, length(baseNb[n]), 0, 1, OIDATA.dptype, OIDATA.dpprm)
          DP = OIDATA.DP[baseNb[n],:]
          DPerr = OIDATA.DPerr[baseNb[n],:]
          Xi[n] = vcat(vec(T3),HDP*vec(DP)  )
          K[n] = vcat(vec(T3err), abs.(HDP)*vec(DPerr))
      else
          Xi[n] = vec(T3)
          K[n] = vec(T3err)
      end
  end
  OIDATA.Xi = Xi
  OIDATA.K = K
  OIDATA.baseNb = baseNb
  OIDATA.orderedCluster= orderedCluster
  return OIDATA
end
###################################################################################
# FUNCTIONS FOR OIFITS DATA TRANSFORMATION
###################################################################################
# Spatial Frequencies construction
# ---------------------------------------------------------------------------------
"""
    spatialfrequencies(U_Coord::Vector, V_Coord::Vector, wvl::Vector) -> (U_3D, V_3D)

Compute `(U, V)` spatial frequency matrices (`nb × nw`) by dividing baseline
coordinates `U_Coord` and `V_Coord` by effective wavelengths `wvl`.
"""
function spatialfrequencies(U_Coord::Vector,V_Coord::Vector,wvl::Vector)
    U_3D = repeat(U_Coord, 1, length(wvl)) ./ repeat(wvl', length(U_Coord), 1)
    V_3D = repeat(V_Coord, 1, length(wvl)) ./ repeat(wvl', length(V_Coord), 1)
    return U_3D,V_3D
end
# ---------------------------------------------------------------------------------
# PHASE CLOSURE INDEX (sample's index) creation
# ---------------------------------------------------------------------------------
"""
    findclosureindex(V2_U_Coord, T3_U1_Coord, T3_U2_Coord, Closure_index, LT3, LFil) -> (Closure_index, LT3, LFil)

Match closure-phase baseline coordinates `(U1, U2, U1 + U2)` against `OI_VIS2`
baseline coordinates `V2_U_Coord` to append triangle indices to `Closure_index`.
"""
function findclosureindex(V2_U_Coord::Vector,T3_U1_Coord::Vector,T3_U2_Coord::Vector,Closure_index::Matrix,LT3::Integer,LFil::Integer)
    utmp = round.(1000 .* V2_U_Coord )
    U1 = round.(1000 .* T3_U1_Coord)
    U2 = round.(1000 .* T3_U2_Coord)
    U3 = round.(1000 .* (T3_U1_Coord .+ T3_U2_Coord))
    for k in 1:length(U1)
        pos1 = LT3 .+ findall(x->(x == U1[k]), utmp)
        pos2 = LT3 .+ findall(x->(x == U2[k]), utmp)
        pos3 = LT3 .+ findall(x->(x == U3[k]), utmp)
        Closure_index = vcat(Closure_index, hcat(pos1, pos2, pos3))
    end
    LT3 = maximum(Closure_index[:])
    LFil = LFil + length(U1)
    return Closure_index, LT3, LFil
end
# ---------------------------------------------------------------------------------
# PAINTER used Differential Visibilities, creation from Differential Visibilities
# ---------------------------------------------------------------------------------
"""
    diffphi(DiffPhi::Array, HDP::SparseMatrixCSC)

Apply the sparse differential-phase operator `HDP` to vectorized differential
phases `DiffPhi` (Eq. 21 of PAINTER).
"""
function diffphi(DiffPhi::Array, HDP::SparseMatrixCSC)
    DiffPhiAB = HDP * vec(DiffPhi)
end
# ---------------------------
"""
    diffphierr(DiffPhierr::Array, HDP::SparseMatrixCSC)

Propagate differential-phase variances `DiffPhierr` through `abs.(HDP)` assuming
independent wavelength channels.
"""
function diffphierr(DiffPhierr::Array, HDP::SparseMatrixCSC)
    DiffPhiABerr = abs.(HDP) * vec(DiffPhierr)
end

# ---------------------------------------------------------------------------------
# INDEPENDENT Phases Closures from index -- to put in PAINTEROIFITS.JL
# ---------------------------------------------------------------------------------
"""
    independentT3(Closure_index::Matrix) -> Dict

Group closure-phase triangles into connected components (independent clusters)
so phase proximal subproblems can be solved independently in parallel.
"""
function independentT3(Closure_index::Matrix)
    Cluster = Dict()
    Index = collect(1:size(Closure_index,1))
    m=0
    while sum(Index)>0
        m+=1
        idxinit = findall(Index.>0)[1]
        Cluster[m] = reshape(Closure_index[Index[idxinit],:],1,3)
        Index[idxinit] = 0
        nn = 0
        while true
            nn+=1
            init = vec(Cluster[m][nn,:])
            Cluster[m], Index = searchfromclusterinlist(Cluster[m],init,Index,Closure_index)
            l = size(Cluster[m],1)
            if  nn==l
                break
            end

          end
      end
    return Cluster
end
"""
    searchfromclusterinlist(Cluster::Matrix, init::Vector, Index::Vector, Closure_index::Matrix) -> (Cluster, Index)

Breadth-first search helper appending all closure triangles sharing any baseline
with `init` into `Cluster` and marking them visited in `Index`.
"""
function searchfromclusterinlist(Cluster::Matrix,init::Vector,Index::Vector,Closure_index::Matrix)
    for n in Index
      if n>0
        if( !isempty( findall( init[1] .== Closure_index[n,:] ) )
          ||!isempty( findall( init[2] .== Closure_index[n,:] ) )
          ||!isempty( findall( init[3] .== Closure_index[n,:] ) ) )
            Cluster = vcat( Cluster , reshape(Closure_index[n,:],1,3) )
            Index[n] = 0
        end
      end
    end
    return Cluster, Index
end
# ---------------------------------------------------------------------------------
# Number of bases in each cluster - tools to create smaller T3 and DP Matrices
# ---------------------------------------------------------------------------------
"""
    basesincluster(Cluster::Dict) -> Dict

Extract the sorted list of unique baseline indices belonging to each independent
closure cluster.
"""
function basesincluster(Cluster::Dict)
    Nc = length(Cluster)
    basenb = Dict()
    for n in 1:Nc
        vecclust = sort( vec( Cluster[n] ) )
        indpos = vcat(1, diff( vecclust ).>0)
        basenb[n] = round.(Int, vecclust[ (vecclust.*indpos).>0 ])
    end
    return basenb
end
# ---------------------------------------------------------------------------------
# Sort bases in Cluster from 1 to Nb base in Cluster
# ---------------------------------------------------------------------------------
"""
    makeclusterordered(Cluster::Dict, baseNb::Dict) -> Dict

Remap global baseline indices inside each cluster to contiguous local indices
`1:length(baseNb[n])`.
"""
function makeclusterordered(Cluster::Dict,baseNb::Dict)
  Nc = length(Cluster)
  theorderedcluster = Dict()
  for n in 1:Nc
      thecluster = Cluster[n]
      baseinthecluster = baseNb[n]
      numberofindependentbaseinthecluster = length(baseinthecluster)
      nt3 = size(thecluster,1)
      orderedbaseinthecluster = collect(1:numberofindependentbaseinthecluster)
      thevectorizedcluster = vec(thecluster)
      theorderedvectorizedcluster = zeros(Float64, size(thevectorizedcluster))
      for m in 1:numberofindependentbaseinthecluster
          cond = findall( thevectorizedcluster .==  baseinthecluster[m])
          theorderedvectorizedcluster[cond] .= orderedbaseinthecluster[m]
        end
      theorderedcluster[n] = reshape(theorderedvectorizedcluster,nt3,3)
  end
  return theorderedcluster
end
# ---------------------------------------------------------------------------------
# T3 rows related to H
# ---------------------------------------------------------------------------------
"""
    t3row(Closure_index::Matrix, Cluster::Dict) -> Dict

Map each cluster's triangles back to their row indices in the global
`Closure_index` matrix.
"""
function t3row(Closure_index::Matrix,Cluster::Dict)
  Nc = length(Cluster)
  rowt3 = Dict()
  for n in 1:Nc
      thecluster = Cluster[n]
      lc = size(thecluster,1)
      rowt3[n] = zeros(lc)
      for m in 1:lc
          rowt3[n][m] = findall( vec(prod(Closure_index .== reshape(thecluster[m,:],1,3), dims=2)) )[1]
      end
      rowt3[n] = round.(Int,rowt3[n])
  end
  return rowt3
end

