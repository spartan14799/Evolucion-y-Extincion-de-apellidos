# Ejecutar desde la raíz con julia --project=. scripts/simular_wright_fisher.jl
using Random: MersenneTwister
include(joinpath(@__DIR__, "..", "src", "wrightFisherModel.jl"))

z0 = [400, 300, 200, 100]
alpha = 0.5
generaciones = 10
trayectoria = simular_wright_fisher(z0, alpha, generaciones; rng=MersenneTwister(2026))

println("Generación\t", join(("Apellido $i" for i in eachindex(z0)), '\t'))
for (columna, conteos) in enumerate(eachcol(trayectoria))
    println(columna - 1, '\t', join(conteos, '\t'))
end
