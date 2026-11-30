using Documenter
using PairedEndMerger

DocMeta.setdocmeta!(PairedEndMerger, :DocTestSetup, :(using PairedEndMerger); recursive=true)

makedocs(;
    modules=[PairedEndMerger],
    sitename="PairedEndMerger.jl",
    repo=Remotes.GitHub("alexology", "PairedEndMerger.jl"),
    authors="Alex Laini",
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://alexology.github.io/PairedEndMerger.jl",
        edit_link="main",
    ),
    pages=[
        "Home" => "index.md",
        "Method" => "method.md",
        "Validation" => "validation.md",
        "API" => "api.md",
    ],
    checkdocs=:exports,
)

deploydocs(; repo="github.com/alexology/PairedEndMerger.jl", devbranch="main")
