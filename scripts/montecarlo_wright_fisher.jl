# julia --project=. --threads=auto scripts/montecarlo_wright_fisher.jl [--medir | --medir-saltos]
using Printf
using Statistics: mean, median
using SHA: sha256
include(joinpath(@__DIR__, "..", "src", "wrightFisherModel.jl"))

function contrastar()
    z0 = [3, 2, 1, 0]
    replicas = 20_000
    println("N = 6, z0 = $z0, $replicas réplicas hasta la fijación por escenario")
    for (alpha, metodo, semilla) in ((0, :multinomial, 2026), (0, :saltos, 2027),
                                     (1, :multinomial, 2028))
        lote = montecarlo_wright_fisher(z0, alpha, replicas; metodo, semilla, horizonte=nothing)
        teoria = iszero(alpha) ? [1/3, 1/3, 1/3, 0] : z0 ./ sum(z0)
        println("\nalpha = $alpha, método = $metodo, censuradas = $(lote.resumen.censuradas)")
        println("Apellido    P teórica    P simulada    Error estándar MC")
        for i in eachindex(z0)
            @printf("%8d    %9.5f    %10.5f    %17.5f\n", i, teoria[i],
                    lote.resumen.probabilidad_observada[i], lote.resumen.error_mc[i])
        end
        @printf("Media de primera extinción %.4f, media de fijación %.4f generaciones\n",
                mean(e.primera_extincion for e in lote.eventos), mean(e.fijacion for e in lote.eventos))
    end
    @printf("Las medias teóricas para alpha = 0 son %.4f y %.4f generaciones\n", 27/7, 2227/63)

    grande = montecarlo_wright_fisher([400, 300, 200, 100], 0, 2_000;
                                     metodo=:saltos, semilla=2029, horizonte=nothing)
    println("\nN = 1000, alpha = 0, 2000 réplicas por saltos")
    println("Fijaciones por apellido ", grande.resumen.fijaciones)
    @printf("Media de primera extinción %.4e, media de fijación %.4e generaciones\n",
            mean(e.primera_extincion for e in grande.eventos), mean(e.fijacion for e in grande.eventos))
end

function tiempo_mediano(simular, replicas, lotes)
    simular(500)  # Compilar el recorrido antes de medir.
    tiempos = Float64[]
    for _ in 1:lotes
        GC.gc()
        push!(tiempos, @elapsed simular(replicas))
    end
    return median(tiempos)
end

function medir()
    z0 = [45, 30, 15, 10]
    simular(r) = montecarlo_wright_fisher(z0, 1.0, r; horizonte=200, semilla=137)
    tiempo = tiempo_mediano(simular, 20_000, 5)
    lote = simular(20_000)
    io = IOBuffer()
    for e in lote.eventos
        println(io, e.primera_extincion, ',', e.fijacion, ',', e.apellido_fijado)
    end
    @printf("20 000 réplicas, K = 4, N = 100, alpha = 1, horizonte = 200, mediana de cinco lotes %.4f s\n", tiempo)
    println("Censuradas ", lote.resumen.censuradas, ", SHA-256 de los eventos en orden ", bytes2hex(sha256(take!(io))))
end

function medir_saltos()
    println("N = 12, z0 = [5, 4, 2, 1], alpha = 0, 3000 réplicas hasta fijación")
    for (metodo, semilla) in ((:multinomial, 91), (:saltos, 92))
        simular(r) = montecarlo_wright_fisher([5, 4, 2, 1], 0, r; metodo, semilla, horizonte=nothing)
        tiempo = tiempo_mediano(simular, 3000, 3)
        @printf("%s, mediana de tres lotes %.4f s\n", string(metodo), tiempo)
    end
end

println("Julia ", VERSION, ", hilos de simulación ", Threads.nthreads(),
        ", procesadores lógicos ", Sys.CPU_THREADS)
if isempty(ARGS)
    contrastar()
elseif ARGS == ["--medir"]
    medir()
elseif ARGS == ["--medir-saltos"]
    medir_saltos()
else
    error("Opciones disponibles: --medir y --medir-saltos.")
end
