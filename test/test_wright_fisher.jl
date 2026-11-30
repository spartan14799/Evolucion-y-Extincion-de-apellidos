using Test
using Random: MersenneTwister
include(joinpath(@__DIR__, "..", "src", "wrightFisherModel.jl"))

@testset "Wright–Fisher generalizado" begin
    @testset "Trayectoria con $metodo" for metodo in (:multinomial, :uniformes)
        z0 = [0, 6, 2, 0, 1]
        inicio = copy(z0)
        for alpha in (0.0, 0.5, 1.0, 2.0)
            rng = MersenneTwister(15)
            z = simular_wright_fisher(z0, alpha, 40; metodo, rng)
            @test size(z) == (5, 41)
            @test z[:, 1] == inicio
            @test all(>=(0), z)
            @test all(==(9), sum(z; dims=1))
            @test all((z[:, 1:end-1] .> 0) .| (z[:, 2:end] .== 0))

            # Continuar con el mismo generador debe reproducir la trayectoria entera.
            rng = MersenneTwister(15)
            tramo = simular_wright_fisher(z0, alpha, 3; metodo, rng)
            @test z[:, 1:4] == tramo
            @test z[:, 4:end] == simular_wright_fisher(tramo[:, end], alpha, 37; metodo, rng)
        end
        @test z0 == inicio
        @test simular_wright_fisher(z0, 0, 0; metodo) == reshape(z0, :, 1)
        @test simular_wright_fisher([0, 1, 0], 0.5, 8; metodo) == repeat([0, 1, 0], 1, 9)
        # Con alpha = 0, dos composiciones del mismo soporte tienen la misma actualización.
        a = simular_wright_fisher([4, 0, 1], 0, 5; metodo, rng=MersenneTwister(7))
        b = simular_wright_fisher([1, 0, 4], 0, 5; metodo, rng=MersenneTwister(7))
        @test a[:, 2:end] == b[:, 2:end]
    end

    @testset "Ley de una generación con $metodo" for metodo in (:multinomial, :uniformes)
        z0 = [4, 1, 0, 1]
        N, replicas = 6, 20_000
        # Probabilidades calculadas a mano para los tres apellidos presentes.
        for (alpha, p) in ((0.0, (1/3, 1/3, 1/3)), (0.5, (1/2, 1/4, 1/4)),
                           (1.0, (2/3, 1/6, 1/6)), (2.0, (8/9, 1/18, 1/18)))
            frecuencias = zeros(Int, N + 1, N + 1)
            rng = MersenneTwister(41)
            for _ in 1:replicas
                z = simular_wright_fisher(z0, alpha, 1; metodo, rng)
                frecuencias[z[1, 2] + 1, z[2, 2] + 1] += 1
            end
            for i in 0:N, j in 0:(N-i)
                k = N - i - j
                prob = binomial(N, i) * binomial(N-i, j) * p[1]^i * p[2]^j * p[3]^k
                error_mc = sqrt(prob * (1 - prob) / replicas)
                @test abs(frecuencias[i + 1, j + 1] / replicas - prob) <= 6 * error_mc + 2 / replicas
            end
        end
    end

    @testset "Entradas" begin
        @test_throws ArgumentError simular_wright_fisher(Int[], 0, 1)
        @test_throws ArgumentError simular_wright_fisher([0, 0], 0, 1)
        @test_throws ArgumentError simular_wright_fisher([2, -1], 1, 1)
        @test_throws ArgumentError simular_wright_fisher([1, 2], 0, -1)
        for alpha in (-0.1, Inf, NaN)
            @test_throws ArgumentError simular_wright_fisher([1, 2], alpha, 1)
        end
        @test_throws ArgumentError simular_wright_fisher([1, 2], 1, 1; metodo=:otro)
    end
end
