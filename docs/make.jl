ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")

# Allow loading PAINTER directly from the root project environment (which pins OIFITS & OptimPackNextGen)
const ROOT_DIR = normpath(joinpath(@__DIR__, ".."))
if !(ROOT_DIR in LOAD_PATH)
    push!(LOAD_PATH, ROOT_DIR)
end

using Documenter
using PAINTER

makedocs(
    sitename = "PAINTER.jl",
    authors = "Antony Schutz, André Ferrari",
    modules = [PAINTER],
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", nothing) == "true",
        canonical = "https://DeVerMyst.github.io/PAINTER.jl/stable/",
        edit_link = "master"
    ),
    checkdocs = :exports,
    pages = [
        "Home" => "index.md",
        "Getting Started" => "installation.md",
        "API & Functions" => "functions.md",
        "Variables & Structures" => "variables.md",
        "Examples & Demos" => "examples.md",
        "Credits & References" => "credits.md",
    ],
)

deploydocs(
    repo = "github.com/DeVerMyst/PAINTER.jl.git",
    devbranch = "master",
    push_preview = false,
)
