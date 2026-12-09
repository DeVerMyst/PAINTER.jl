# Compute line coverage for PAINTER.jl core sources (src/*.jl, excluding src/demo/),
# write lcov.info and GitHub Actions step summary, and enforce a minimum threshold.

const THRESHOLD = length(ARGS) >= 1 ? parse(Float64, ARGS[1]) : 80.0
const SRC_DIR = normpath(joinpath(@__DIR__, "..", "src"))

function collect_coverage(src_dir::String)
    by_src = Dict{String, Vector{Union{Nothing, Int}}}()

    # Discover all top-level .jl files in src/ (excluding src/demo/)
    for f in sort(readdir(src_dir))
        endswith(f, ".jl") || continue
        full = joinpath(src_dir, f)
        isfile(full) || continue
        by_src[full] = Union{Nothing, Int}[]
    end

    # Aggregate counts across all .cov files (multiple PIDs possible)
    for f in sort(readdir(src_dir))
        endswith(f, ".cov") || continue
        p = joinpath(src_dir, f)
        src = replace(p, r"\.\d+\.cov$" => "")
        src = replace(src, r"\.cov$" => "")
        haskey(by_src, src) || continue

        lines = readlines(p)
        counts = by_src[src]
        if isempty(counts)
            resize!(counts, length(lines))
            fill!(counts, nothing)
        end
        for (i, line) in enumerate(lines)
            i > length(counts) && break
            m = match(r"^\s*(\d+|-)\s", line)
            m === nothing && continue
            m.captures[1] == "-" && continue
            val = parse(Int, m.captures[1])
            counts[i] = counts[i] === nothing ? val : counts[i] + val
        end
    end

    return by_src
end

function write_lcov(by_src::Dict{String, Vector{Union{Nothing, Int}}}, outpath::String)
    open(outpath, "w") do io
        for src in sort(collect(keys(by_src)))
            counts = by_src[src]
            rel = replace(relpath(src, normpath(joinpath(@__DIR__, ".."))), "\\" => "/")
            println(io, "SF:", rel)
            lf = 0
            lh = 0
            for (i, c) in enumerate(counts)
                c === nothing && continue
                lf += 1
                c > 0 && (lh += 1)
                println(io, "DA:", i, ",", c)
            end
            println(io, "LF:", lf)
            println(io, "LH:", lh)
            println(io, "end_of_record")
        end
    end
end

const COMPILE_TIME_ONLY_FILES = Set(["PAINTER.jl", "optpckpt.jl"])

function count_code_lines(filepath::String)
    n = 0
    for line in eachline(filepath)
        s = strip(line)
        (isempty(s) || startswith(s, "#")) && continue
        n += 1
    end
    return n
end

function main()
    by_src = collect_coverage(SRC_DIR)
    total_cov = 0
    total_lines = 0

    rows = String[]
    println("PAINTER.jl Code Coverage Report (core src/*.jl)")
    println("="^64)
    for src in sort(collect(keys(by_src)))
        counts = by_src[src]
        cov = count(x -> x !== nothing && x > 0, counts)
        tot = count(x -> x !== nothing, counts)
        if tot == 0
            basename(src) in COMPILE_TIME_ONLY_FILES && continue
            tot = count_code_lines(src)
        end
        total_cov += cov
        total_lines += tot
        pct = tot > 0 ? round(100.0 * cov / tot; digits=2) : 100.0
        rel = replace(relpath(src, normpath(joinpath(@__DIR__, ".."))), "\\" => "/")
        println(rpad(rel, 35), " ", lpad(cov, 5), " / ", lpad(tot, 5), " (", lpad(pct, 6), "%)")
        push!(rows, "| `$(rel)` | $(cov) | $(tot) | $(pct)% |")
    end

    total_pct = total_lines > 0 ? round(100.0 * total_cov / total_lines; digits=2) : 0.0
    println("-"^64)
    println(rpad("TOTAL", 35), " ", lpad(total_cov, 5), " / ", lpad(total_lines, 5), " (", lpad(total_pct, 6), "%)")
    println("Required minimum coverage: $(THRESHOLD)%")

    lcov_path = normpath(joinpath(@__DIR__, "..", "lcov.info"))
    write_lcov(by_src, lcov_path)
    println("Wrote LCOV report to: $(lcov_path)")

    badge_color = total_pct >= 90.0 ? "brightgreen" :
                  total_pct >= 80.0 ? "green" :
                  total_pct >= 60.0 ? "yellow" : "red"
    badge_path = normpath(joinpath(@__DIR__, "..", "coverage.json"))
    open(badge_path, "w") do io
        println(io, "{")
        println(io, "  \"schemaVersion\": 1,")
        println(io, "  \"label\": \"coverage\",")
        println(io, "  \"message\": \"$(round(total_pct; digits=1))%\",")
        println(io, "  \"color\": \"$(badge_color)\"")
        println(io, "}")
    end
    println("Wrote Shields.io badge JSON to: $(badge_path)")

    if haskey(ENV, "GITHUB_STEP_SUMMARY") && !isempty(ENV["GITHUB_STEP_SUMMARY"])
        open(ENV["GITHUB_STEP_SUMMARY"], "a") do io
            println(io, "### PAINTER.jl Test Coverage")
            println(io, "")
            println(io, "| File | Covered | Total | Coverage |")
            println(io, "| :--- | ---: | ---: | ---: |")
            for r in rows
                println(io, r)
            end
            println(io, "| **TOTAL** | **$(total_cov)** | **$(total_lines)** | **$(total_pct)%** |")
            println(io, "")
            status = total_pct >= THRESHOLD ? "PASSED" : "FAILED"
            println(io, "Coverage threshold (`>= $(THRESHOLD)%`): **$(status)**")
        end
    end

    if total_pct < THRESHOLD
        println(stderr, "ERROR: Coverage $(total_pct)% is below required threshold $(THRESHOLD)%.")
        exit(1)
    end
end

main()
