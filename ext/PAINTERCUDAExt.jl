###################################################################################
# Antony Schutz 2015, ANR - POLCA - 2016
# updated Antony Schutz 2026
# PAINTER CUDA GPU Extension (Julia 1.10 Package Extension)
###################################################################################
module PAINTERCUDAExt

using PAINTER
using CUDA
using KernelAbstractions

function __init__()
    println("[PAINTERCUDAExt] NVIDIA CUDA GPU Package Extension Loaded Successfully!")
    if CUDA.functional()
        dev = CUDA.device()
        println("[PAINTERCUDAExt] Active GPU Device: ", CUDA.name(dev), " (", round(CUDA.totalmem(dev)/1024^3, digits=1), " GB VRAM)")
    else
        println("[PAINTERCUDAExt] WARNING: CUDA package loaded, but no functional CUDA GPU driver detected.")
    end
end

function PAINTER.to_gpu_pdata(PDATA::PAINTER_Data)
    if CUDA.functional()
        println("[PAINTERCUDAExt] Transferring 3D ADMM Matrices to NVIDIA GPU VRAM (CuArray)...")
        if !isempty(PDATA.x) PDATA.x = CuArray(PDATA.x) end
        if !isempty(PDATA.z) PDATA.z = CuArray(PDATA.z) end
        if !isempty(PDATA.v) PDATA.v = CuArray(PDATA.v) end
        if !isempty(PDATA.w) PDATA.w = CuArray(PDATA.w) end
        if !isempty(PDATA.r) PDATA.r = CuArray(PDATA.r) end
        if !isempty(PDATA.yc) PDATA.yc = CuArray(PDATA.yc) end
        if !isempty(PDATA.y_v2) PDATA.y_v2 = CuArray(PDATA.y_v2) end
        if !isempty(PDATA.y_phi) PDATA.y_phi = CuArray(PDATA.y_phi) end
        if !isempty(PDATA.tau_s) PDATA.tau_s = CuArray(PDATA.tau_s) end
        if !isempty(PDATA.tau_w) PDATA.tau_w = CuArray(PDATA.tau_w) end
        if !isempty(PDATA.tau_v) PDATA.tau_v = CuArray(PDATA.tau_v) end
        if !isempty(PDATA.tau_r) PDATA.tau_r = CuArray(PDATA.tau_r) end
        if !isempty(PDATA.tau_xc) PDATA.tau_xc = CuArray(PDATA.tau_xc) end
        if !isempty(PDATA.tau_pwc) PDATA.tau_pwc = CuArray(PDATA.tau_pwc) end
        if !isempty(PDATA.tau_xic) PDATA.tau_xic = CuArray(PDATA.tau_xic) end
    end
    return PDATA
end

function PAINTER.to_cpu_pdata(PDATA::PAINTER_Data)
    if typeof(PDATA.x) <: CuArray PDATA.x = Array(PDATA.x) end
    if typeof(PDATA.z) <: CuArray PDATA.z = Array(PDATA.z) end
    if typeof(PDATA.v) <: CuArray PDATA.v = Array(PDATA.v) end
    if typeof(PDATA.w) <: CuArray PDATA.w = Array(PDATA.w) end
    if typeof(PDATA.r) <: CuArray PDATA.r = Array(PDATA.r) end
    if typeof(PDATA.yc) <: CuArray PDATA.yc = Array(PDATA.yc) end
    if typeof(PDATA.y_v2) <: CuArray PDATA.y_v2 = Array(PDATA.y_v2) end
    if typeof(PDATA.y_phi) <: CuArray PDATA.y_phi = Array(PDATA.y_phi) end
    return PDATA
end

end # module PAINTERCUDAExt
