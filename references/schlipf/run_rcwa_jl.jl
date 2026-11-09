# The six devices of Schlipf and Fischer, Opt. Express 29, 36201 (2021), Table 1, by the authors'
# own code, RigorousCoupledWaveAnalysis.jl (https://github.com/jonschlipf/RigorousCoupledWaveAnalysis.jl),
# as in its examples/augel2018.jl: ETM, TE source, theta 1e-5 deg, 1300 nm, analyte n 1.349, 1.35,
# 1.351. Writes R, T and the power flow into the top of each layer (their sign: negative downward).
#
# Their code is GPL-3 and is not copied here. Setup (WSL, Julia 1.10): clone it, check out a6496a7
# (November 2021, just after the paper; the current master has an unresolved merge conflict in
# src/Common/Common.jl), delete Manifest.toml and the [compat] section of Project.toml (pinned to
# 2021 versions that no longer install), then
#
#     julia --project=<clone> run_rcwa_jl.jl <N> > rcwa_jl_N<N>.csv
using RigorousCoupledWaveAnalysis
Si = InterpolPerm(RigorousCoupledWaveAnalysis.si_schinke)
Ge = InterpolPerm(RigorousCoupledWaveAnalysis.ge_nunley)
SiO2 = ModelPerm(RigorousCoupledWaveAnalysis.sio2_malitson)
Al = ModelPerm(RigorousCoupledWaveAnalysis.al_rakic)

function device(n, p, d, hal, hsio2)
    nha = PatternedLayer(hal, [Al, ConstantPerm(n^2)], [Circle(d / p)])
    films = [SimpleLayer(20, Si), SimpleLayer(20, Ge), SimpleLayer(480, Ge)]
    layers = hsio2 > 0 ? [nha; SimpleLayer(hsio2, SiO2); films] : [nha; films]
    return RCWAModel(layers, ConstantPerm(n^2), Si)
end

N = parse(Int, ARGS[1])
λ = 1300.0
designs = [("Augel", 950, 480, 100, 50), ("r=10", 940, 695, 87, 77), ("r=30", 946, 699, 89, 56),
           ("r=100", 951, 703, 114, 4), ("r=300", 957, 739, 103, 5), ("r=1000", 956, 682, 97, 0)]
println("design,n,R,T,flows")
for (name, p, d, hal, hsio2) in designs, n in (1.349, 1.35, 1.351)
    grd = rcwagrid(N, N, p, p, 1E-5, 0, λ, ConstantPerm(n^2))
    ste, stm = rcwasource(grd)
    R, T, flw = etm_reftra_flows(ste, device(n, p, d, hal, hsio2), grd, λ)
    println(join([name; string(n); string(R); string(T); string.(flw)], ","))
end
