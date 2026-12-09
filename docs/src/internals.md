```@meta
CurrentModule = PAINTER
```

# Internals & Developer API

This page documents all internal (non-exported) functions of `PAINTER.jl`, extracted
automatically from the Julia source docstrings. They can be accessed with the
`PAINTER.` module prefix (e.g. `PAINTER.proxphase`).

## ADMM Core & Proximal Operators

```@docs
painteradmm
estimx_par
proxv2!
paintercubicroots
proxphase
costgradphi!
```

## OIFITS Parsing & Closure Clusters

```@docs
readoifits
independentT3data
spatialfrequencies
findclosureindex
diffphi
diffphierr
independentT3
searchfromclusterinlist
basesincluster
makeclusterordered
t3row
```

## Constant Matrices, Von Mises Weights & NUFFT

```@docs
phasetophasediff
alldp
nodp
alldpref
diagdp
framedp
slidingdp
ItKappa
IterInKappa
planarray_par
toplan
nudft3d_par
non_uniform_dft_par
invmat_par
toinv
```

## Initialization & Validation

```@docs
checkPack
painterinputinit
painterdatainit
painterinit
checkmask
inityc
checkinit
painterarrayinit
painterautoparametersinit
compute_hessianVP
painterlagrangemultipliersinit
```

## Plotting & GPU Transfer Fallbacks

```@docs
createsubplotindex
to_gpu
to_cpu
to_gpu_pdata
to_cpu_pdata
```
