using Test
using Statistics: mean, std
include(joinpath(@__DIR__, "..", "src", "wrightFisherModel.jl"))

@testset "Monte Carlo de Wright–Fisher" begin
    @testset "Eventos observados" begin
        z = [2 1 3 4; 1 1 1 0; 1 2 0 0; 0 0 0 0]
        @test eventos_wright_fisher(z) == (primera_extincion=2, fijacion=3, apellido_fijado=1)
        @test isequal(eventos_wright_fisher(z[:, 1:3]),
                      (primera_extincion=2, fijacion=missing, apellido_fijado=missing))
        @test isequal(eventos_wright_fisher(z[:, 1:1]),
                      (primera_extincion=missing, fijacion=missing, apellido_fijado=missing))
        lote = montecarlo_wright_fisher([0, 4, 0], 0, 3; horizonte=0)
        @test all(e -> isequal(e, (primera_extincion=missing, fijacion=0, apellido_fijado=2)), lote.eventos)
        @test lote.resumen.fijaciones == [0, 3, 0]
    end

    @testset "Mismos resultados por réplica con $metodo" for metodo in (:multinomial, :uniformes, :saltos)
        z0 = [3, 0, 2, 1]
        alpha = metodo == :saltos ? 0 : 0.6
        opciones = (; metodo, horizonte=8, semilla=35)
        sec = montecarlo_wright_fisher(z0, alpha, 200; opciones..., paralelo=false, guardar_trayectorias=true)
        par = montecarlo_wright_fisher(z0, alpha, 200; opciones..., paralelo=true, guardar_trayectorias=true)
        @test isequal(sec, par)
        prefijo = montecarlo_wright_fisher(z0, alpha, 97; opciones...)
        @test isnothing(prefijo.trayectorias)
        @test isequal(prefijo.eventos, sec.eventos[1:97])
        @test length(unique(sec.eventos)) > 1
        @test sum(sec.resumen.fijaciones) + sec.resumen.censuradas == 200
        @test 0 < sec.resumen.censuradas < 200
        @test sec.resumen.probabilidad_observada == sec.resumen.fijaciones ./ 200
        @test sec.resumen.fijaciones[2] == 0
        if metodo == :saltos
            for (historia, evento) in zip(sec.trayectorias, sec.eventos)
                @test first(historia) == (generacion=0, activos=[1, 3, 4])
                @test all(i -> historia[i].generacion < historia[i+1].generacion <= 8 &&
                               issubset(historia[i+1].activos, historia[i].activos) &&
                               length(historia[i+1].activos) < length(historia[i].activos),
                          1:(length(historia)-1))
                @test isequal(evento.primera_extincion, length(historia)>1 ? historia[2].generacion : missing)
                ultimo = last(historia)
                @test isequal(evento.fijacion, length(ultimo.activos)==1 ? ultimo.generacion : missing)
            end
        else
            @test all(isequal(eventos_wright_fisher(z), e) for (z,e) in zip(sec.trayectorias, sec.eventos))
            @test all(size(z, 2) == coalesce(e.fijacion, 8) + 1 for (z,e) in zip(sec.trayectorias, sec.eventos))
            # Coincidencia con el simulador original usando el mismo flujo inicial.
            rng = _flujos_wf(35, 1)(1)
            fijo = simular_wright_fisher(z0, alpha, 8; metodo, rng)
            @test sec.trayectorias[1] == fijo[:, 1:size(sec.trayectorias[1], 2)]
        end
        for (inicio, h) in (([0, 1, 0], nothing), ([0, 3, 0], 0), (z0, 0))
            lote = montecarlo_wright_fisher(inicio, alpha, 1; metodo, horizonte=h, guardar_trayectorias=true)
            e = only(lote.eventos)
            @test ismissing(e.primera_extincion)
            @test isequal(e.fijacion, inicio == z0 ? missing : 0)
            @test isequal(e.apellido_fijado, inicio == z0 ? missing : 2)
        end
    end

    @testset "Leyes de fijación y reloj de la cadena reducida" begin
        # Filas y columnas en orden 1, 2, 3 apellidos vivos, calculadas por ocupación para N=6.
        R = [1 0 0; 1/32 31/32 0; 3/729 186/729 540/729]
        replicas = 12_000
        for (alpha, metodo, semilla) in ((0, :multinomial, 81), (0, :saltos, 83), (1, :multinomial, 85))
            lote = montecarlo_wright_fisher([3, 2, 1, 0], alpha, replicas; metodo, semilla, horizonte=nothing)
            @test lote.resumen.censuradas == 0
            teoria = alpha == 0 ? [1/3, 1/3, 1/3, 0] : [1/2, 1/3, 1/6, 0]
            errores = sqrt.(teoria .* (1 .- teoria) ./ replicas)
            @test all(abs.(lote.resumen.probabilidad_observada .- teoria) .<= 6 .* errores)
            if alpha == 0
                primera = [Int(e.primera_extincion) for e in lote.eventos]
                fijacion = [Int(e.fijacion) for e in lote.eventos]
                @test abs(mean(primera) - 27/7) < 6 * std(primera) / sqrt(replicas)
                @test abs(mean(fijacion) - 2227/63) < 6 * std(fijacion) / sqrt(replicas)
                for t in (1, 4, 15, 60)
                    p = (R^t)[3, 1]
                    @test abs(count(<=(t), fijacion)/replicas - p) < 6 * sqrt(p*(1-p)/replicas)
                end
            end
        end
    end

    @testset "Pérdidas simultáneas y destino del primer salto" begin
        replicas = 8000
        lote = montecarlo_wright_fisher([2, 1, 1], 0, replicas; metodo=:saltos, horizonte=2,
                                        guardar_trayectorias=true, semilla=24)
        for destino in ([1], [2], [3], [1,2], [1,3], [2,3])
            # N=4: 1 asignación para un singleton y 14 para cada pareja. Hay 36 bucles de 81.
            p = (1 + 36/81) * (length(destino) == 1 ? 1 : 14) / 81
            observadas = count(h -> length(h)>1 && h[2].activos==destino, lote.trayectorias)
            @test abs(observadas/replicas - p) < 6 * sqrt(p*(1-p)/replicas)
        end
    end

    @testset "Reloj entero más allá de Float64 e inclusión del horizonte" begin
        z0 = [550, 0, 550]
        @test _tabla_saltos_wf(1100, 2)[1].probabilidad == 1 // big(2)^1099
        simular(h) = only(montecarlo_wright_fisher(z0, 0, 1; metodo=:saltos, horizonte=h, semilla=42).eventos)
        evento = simular(nothing)
        @test evento.fijacion isa BigInt
        @test evento.fijacion > big(2)^1024
        @test evento.primera_extincion == evento.fijacion
        @test isequal(simular(evento.fijacion), evento)
        @test all(ismissing, simular(evento.fijacion - 1))
    end

    @testset "Inicialización uniforme por réplica con $metodo" for metodo in (:multinomial, :saltos)
        opciones = (; metodo, horizonte=0, semilla=103, guardar_trayectorias=true)
        lote = montecarlo_wright_fisher(2, 3, 0, 4000; opciones...)
        @test isequal(lote, montecarlo_wright_fisher(2, 3, 0, 4000; opciones..., paralelo=false))
        # Con dos personas, 1/3 de las generaciones iniciales ya tiene un solo apellido.
        @test abs(sum(lote.resumen.fijaciones)/4000 - 1/3) < 6 * sqrt((1/3)*(2/3)/4000)
        @test all(e -> ismissing(e.primera_extincion), lote.eventos)
        @test all(e -> ismissing(e.fijacion) || iszero(e.fijacion), lote.eventos)
        @test length(unique(lote.trayectorias)) == 6
        completas = montecarlo_wright_fisher(2, 3, 0, 100; metodo, horizonte=nothing)
        @test completas.resumen.censuradas == 0
    end

    @testset "Entradas" begin
        @test_throws ArgumentError montecarlo_wright_fisher([2, 1], 0.5, 2; metodo=:saltos)
        @test_throws ArgumentError montecarlo_wright_fisher([2, 1], 0, 0)
        @test_throws ArgumentError montecarlo_wright_fisher([2, 1], 0, 2; horizonte=-1)
        @test_throws ArgumentError montecarlo_wright_fisher([0, 0], 0, 2)
        @test_throws ArgumentError montecarlo_wright_fisher([2, 1], 0, 2; semilla=-1)
        @test_throws ArgumentError montecarlo_wright_fisher([2, 1], 0, 2; metodo=:otro)
        @test_throws ArgumentError montecarlo_wright_fisher(2, 0, 0, 2)
        @test_throws ArgumentError montecarlo_wright_fisher(2, 3, -0.1, 2)
    end
end
