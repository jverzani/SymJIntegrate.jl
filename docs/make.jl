using SymJIntegrate
using Documenter

DocMeta.setdocmeta!(SymJIntegrate, :DocTestSetup, :(using SymJIntegrate); recursive=true)

makedocs(;
    modules=[SymJIntegrate],
    authors="jverzani <jverzani@gmail.com> and contributors",
    sitename="SymJIntegrate.jl",
    format=Documenter.HTML(;
        canonical="https://jverzani.github.io/SymJIntegrate.jl",
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
    ],
)

deploydocs(;
    repo="github.com/jverzani/SymJIntegrate.jl",
    devbranch="main",
)
