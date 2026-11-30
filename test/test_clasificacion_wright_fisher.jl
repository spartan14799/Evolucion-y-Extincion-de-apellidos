using Test
using Statistics: mean, std
include(joinpath(@__DIR__, "..", "src", "wrightFisherModel.jl"))

@testset "Retornos, visitas y fundamental de Wright–Fisher" begin
    @testset "Primer paso positivo y extensión absorbente" begin
        z = [2 1 2 0; 1 2 1 3; 0 0 0 0]
        ds = [[2,1,0], [1,2,0], [3,0,0], [0,3,0], [0,0,3]]
        v = medir_trayectoria_wf(z, ds; horizonte=5, cortes=[5,0,1,2,3])
        @test v.T_positivo == [2,1,Inf,3,Inf]
        @test v.R == [1,1,0,3,0]
        @test [f.vivos for f in v.fotos] == [2,2,2,1,1]
        @test v.fotos[2].cuota_primero == 1/3
        @test v.fotos[1].diversidad ≈ 4/9
        @test medir_trayectoria_wf(z, ds; horizonte=nothing).R == [1,1,0,Inf,0]
        corto = medir_trayectoria_wf(z, ds; horizonte=1)
        @test isequal(corto.T_positivo, [missing,1,missing,missing,Inf])
        @test corto.R == [0,1,0,0,0]
        inicio_absorbente = reshape([0,3,0], :, 1)
        @test ismissing(only(medir_trayectoria_wf(inicio_absorbente, [ds[4]]).T_positivo))
        @test medir_trayectoria_wf(inicio_absorbente, ds; horizonte=nothing).T_positivo == [Inf,Inf,Inf,1,Inf]
        @test_throws ArgumentError medir_trayectoria_wf(z[:,1:2], ds; horizonte=5)
        @test_throws ArgumentError medir_trayectoria_wf(z[:,1:2], ds; horizonte=nothing)
        @test_throws ArgumentError medir_trayectoria_wf(z, ds; horizonte=2, cortes=[3])
        @test_throws ArgumentError clasificar_wright_fisher([2,1], 1, [[1,2]], 1; metodo=:saltos)
        @test_throws ArgumentError clasificar_wright_fisher([2,1], 1, [[0,2]], 1)
    end

    @testset "Intervalos generacionales en la cadena de saltos" begin
        historia = _SaltoWF[(generacion=0,activos=[1,2,3]), (generacion=3,activos=[1,2]),
                             (generacion=8,activos=[1])]
        ds = [[1,2,3], [1,2], [1], [2,3]]
        v = medir_trayectoria_wf(historia, ds; horizonte=10, cortes=[0,2,3,7,8,10])
        @test v.T_positivo == [1,3,8,Inf]
        @test v.R == [2,5,3,0]
        @test [f.vivos for f in v.fotos] == [3,3,2,2,1,1]
        @test ismissing(v.fotos[1].cuota_primero) && v.fotos[end].cuota_primero == 1
        @test medir_trayectoria_wf(historia, ds; horizonte=nothing).R == [2,5,Inf,0]
        @test isequal(medir_trayectoria_wf(historia, ds; horizonte=0).T_positivo, fill(missing,4))
        @test isequal(medir_trayectoria_wf(historia, ds; horizonte=3).T_positivo, [1,3,missing,Inf])
        al_primer_paso = _SaltoWF[(generacion=0,activos=[1,2]), (generacion=1,activos=[1])]
        @test medir_trayectoria_wf(al_primer_paso, [[1,2],[1]]; horizonte=nothing).T_positivo == [Inf,1]
        largo = clasificar_wright_fisher([550,550,0], 0, [[1,2],[1],[3]], 3;
                                         semilla=42, horizonte=nothing, metodo=:saltos)
        @test largo.R[1,1] > big(2)^1024
        fila = resumir_clasificacion_wf(largo)
        @test fila[1].N_fundamental - fila[1].G == 1
        @test fila[2].G == Inf && ismissing(fila[2].N_fundamental) && fila[3].G == 0
        @test all(==(Inf), largo.T_positivo[:,3])
    end

    @testset "Misma medición en línea, guardada y por hilos" begin
        z0 = [3,2,1]
        for metodo in (:multinomial,:uniformes,:saltos), H in (0,7,nothing)
            saltos = metodo == :saltos
            ds = saltos ? [[1,2,3], [1,2], [1]] : [z0, [4,2,0], [6,0,0]]
            alpha = saltos ? 0 : 1
            cortes = H == 0 ? [0] : [0,1,4,7]
            opt = (; horizonte=H, metodo, semilla=825)
            sec = clasificar_wright_fisher(z0, alpha, ds, 60; opt..., cortes, paralelo=false)
            par = clasificar_wright_fisher(z0, alpha, ds, 60; opt..., cortes, paralelo=true)
            @test isequal(sec, par)
            mc = montecarlo_wright_fisher(z0, alpha, 60; opt..., guardar_trayectorias=true)
            @test isequal(mc.eventos, sec.eventos)
            @test all(eachindex(mc.trayectorias)) do b
                m = medir_trayectoria_wf(mc.trayectorias[b], ds; horizonte=H, cortes)
                isequal(m.T_positivo, sec.T_positivo[b,:]) && m.R == sec.R[b,:] && isequal(m.fotos, sec.fotos[b,:])
            end
        end
    end

    @testset "Matriz neutral conocida, N=3" begin
        ds = [[2,1], [1,2], [3,0], [0,3]]
        B = 12_000
        lote = clasificar_wright_fisher(first(ds), 1, ds, B; horizonte=nothing, semilla=9103)
        fila = resumir_clasificacion_wf(lote)
        # Q = [4/9 2/9; 2/9 4/9]. La primera fila de (I-Q)^(-1) es [15/7, 6/7].
        for (j,p,g) in ((1,8/15,8/7), (2,2/5,6/7))
            @test abs(fila[j].f-p) < 6sqrt(p*(1-p)/B)
            @test abs(fila[j].G-g) < 6fila[j].ee_G
            @test fila[j].N_fundamental == fila[j].G + (j == 1)
        end
        @test fila[1].M_ii == Inf && isfinite(fila[1].media_condicional)
        @test abs(fila[1].f_paso1 - 4/9) < 6sqrt((4/9)*(5/9)/B)
        @test abs(fila[3].f - 2/3) < 6sqrt((2/3)*(1/3)/B)
        @test fila[3].G == Inf && ismissing(fila[3].N_fundamental)
        @test all(iszero(v.censurados) for v in fila)
        dist = distribucion_primer_paso_wf(lote, 1)
        @test sum(v.frecuencia for v in dist) == B
        @test first(dist).tiempo == 1 && first(dist).proporcion == fila[1].f_paso1
        @test isinf(last(dist).tiempo) && last(dist).frecuencia == fila[1].imposibles
        cero = clasificar_wright_fisher(ds[1], 1, ds, 1; horizonte=0)
        uno = first(resumir_clasificacion_wf(cero))
        @test uno.G == 0 && uno.N_fundamental == 1 && uno.media_restringida == 0 && ismissing(uno.ee_G)
        @test ismissing(only(distribucion_primer_paso_wf(cero,1)).tiempo)
        vertice = clasificar_wright_fisher(ds[3], 1, ds, 2; horizonte=nothing)
        @test resumir_clasificacion_wf(vertice)[3].M_ii == 1
    end

    @testset "Proyección de conteos y saltos frente a una fila exacta, alpha=0" begin
        B = 6000
        z0, ds = [3,2,1], [[1,2,3],[1,2]]
        directa = montecarlo_wright_fisher(z0, 0, B; horizonte=nothing, semilla=199,
                                            guardar_trayectorias=true)
        proyectadas = [medir_trayectoria_wf(z, ds; horizonte=nothing, soportes=true) for z in directa.trayectorias]
        saltos = clasificar_wright_fisher(z0, 0, ds, B; metodo=:saltos, horizonte=nothing, semilla=707)
        # Hay 540 asignaciones sobreyectivas a las tres etiquetas y 62 a una pareja dada, de 3^6.
        for (j,p,g) in ((1,20/27,20/7), (2,62/189,32*62/189))
            for visitas in ([Int(m.R[j]) for m in proyectadas], Int.(saltos.R[:,j]))
                @test abs(mean(visitas)-g) < 6std(visitas)/sqrt(B)
                @test abs(count(>(0), visitas)/B-p) < 6sqrt(p*(1-p)/B)
            end
        end
    end
end
