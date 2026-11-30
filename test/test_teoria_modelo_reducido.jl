using Test
include(joinpath(@__DIR__, "..", "src", "wrightFisherTeoriaReducida.jl"))
include(joinpath(@__DIR__, "..", "src", "wrightFisherModel.jl"))

@testset "Teoría exacta del modelo reducido" begin
    @testset "Dos apellidos y dos personas" begin
        t = teoria_soportes_wf(2,2)
        @test t.estados == [[1,2],[1],[2]]
        @test t.P == [1//2 1//4 1//4; 0 1 0; 0 0 1]
        @test t.F == [1//2 1//2 1//2; 0 1 0; 0 0 1]
        @test t.G == [1 Inf Inf; 0 Inf 0; 0 0 Inf]
        @test only(t.fundamental) == 2
        @test t.media_condicional[1,:] == [1,2,2]
        @test ismissing(t.media_condicional[2,3])
        @test t.M == [Inf Inf Inf; Inf 1 Inf; Inf Inf 1]
        for n in 1:6
            @test primer_paso_reducido(t,1,n)[1] == (n==1 ? 1//2 : 0)
            @test primer_paso_reducido(t,2,n)[1] == 1//2^(n+1)
            @test cola_visitas_reducida(ley_visitas_reducida(t,1,1),n) ≈ 1//2^n
        end
        @test primer_paso_reducido(t,2,0) == [0,0,0]
        @test ley_visitas_reducida(t,1,2) == (p_cero=1//2,p_positiva=1//2,delta=0,p_infinito=1//2)
        @test ley_visitas_reducida(t,2,3).p_cero == 1
        @test_throws ArgumentError primer_paso_reducido(t,1,-1)
        @test_throws ArgumentError cola_visitas_reducida(ley_visitas_reducida(t,1,1),0)
    end

    @testset "Las pérdidas simultáneas pueden saltarse todos los pares" begin
        t = teoria_soportes_wf(3,3)
        @test t.fundamental[1,:] == [9//7,8//7,8//7,8//7]
        @test sum(t.fundamental[1,:]) == 33//7
        @test t.F[1,2] == 2//7 && t.F[1,5] == 1//3
        @test t.media_condicional[1,2] == 9//7 && t.media_condicional[1,5] == 33//7
        ley = ley_visitas_reducida(t,1,2)
        @test ley.p_cero == 5//7 && ley.delta == 1//4
        @test ley.p_positiva/ley.delta == 8//7
        # Comprobación directa de la ley de visitas con el acelerador, incluidas salidas en t=1.
        B = 4096
        lote = clasificar_wright_fisher([1,1,1],0,t.estados,B; horizonte=nothing, metodo=:saltos, semilla=840)
        for (umbral,p) in ((1,2//7),(2,3//14),(4,27//224))
            simulada = count(>=(umbral),lote.R[:,2])/B
            @test abs(simulada-p) < 6sqrt(p*(1-p)/B)
        end
        p_directa = count(isequal(1),lote.T_positivo[:,5])/B
        @test abs(p_directa-1//27) < 6sqrt((1//27)*(26//27)/B)
        @test 0 < count(isinf,lote.T_positivo[:,1]) < B
    end

    @testset "Identidades exactas y precisión con N=1000" begin
        t = teoria_soportes_wf(1000,4)
        @test length(t.estados)==15 && size(t.fundamental)==(11,11)
        @test all(==(1),sum(t.P;dims=2))
        @test (I-t.Q)*t.fundamental == I
        @test t.G[t.transitorios,t.transitorios] + I == t.fundamental
        @test all(==(1),sum(t.absorcion;dims=2))
        @test all(t.F[i,j] == (only(t.estados[j]) in t.estados[i] ? 1//length(t.estados[i]) : 0)
                  for i in eachindex(t.estados), j in t.absorbentes)
        @test t.delta[1] == (4big(3)^1000 - 6big(2)^1000 + 4)//big(4)^1000
        j = findfirst(==([1,2]),t.estados)
        @test t.delta[j] == 1//big(2)^999
        @test t.fundamental[j,j] == big(2)^999 && t.G[j,j] == big(2)^999-1
        @test t.P[1,first(t.absorbentes)] == 1//big(4)^1000
        @test t.F[j,j] < 1 && Float64(t.F[j,j]) == 1
        cola = cola_visitas_reducida(ley_visitas_reducida(t,j,j),big(2)^999)
        @test abs(cola-exp(-big(1.0))) < big"1e-72"
        @test all(i -> isinf(t.M[i,i]), t.transitorios) && all(i -> t.M[i,i]==1,t.absorbentes)
        @test all(j -> primer_paso_reducido(t,j,2)[j]==0, eachindex(t.estados))
        @test t.fundamental[1,1]+t.fundamental[2,2]+t.fundamental[j,j] > sum(t.fundamental[1,:])
    end
    @testset "Solo soportes físicamente posibles" begin
        t = teoria_soportes_wf(1,3)
        @test t.P == I && t.F == I && t.estados == [[1],[2],[3]]
        @test isempty(t.fundamental) && all(==(1),diag(t.M))
        @test length(soportes_reducidos(2,4))==10
        @test_throws ArgumentError teoria_soportes_wf(0,4)
    end
end
