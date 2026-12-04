if !@isdefined api_test
    include("utils.jl")
end

using Test
import LinearAlgebra
import JuMP
import MathOptInterface as MOI
import MultivariatePolynomials as MP
import StarAlgebras as SA
using MultivariateBases
import MultivariateBases as MB
using DynamicPolynomials

@testset "StarAlgebras" begin
    @polyvar x
    full = MB.FullBasis{MB.Chebyshev}(x)
    a = MB.algebra_element(SA.coeffs(1 // 1 * x), full)
    @test a == MB.convert_basis(full, MB.algebra_element(x))
    b = a * a
    expected = MB.algebra_element(SA.coeffs((1 // 2) * (1 + x^2)), full)
    @test b == expected
    c = b * b
    @test SA.coeffs(c) == SA.coeffs(3 // 8 + 1 // 2 * x^2 + 1 // 8 * x^4)
    c1 = MB.convert_basis(full, MB.algebra_element(constant_monomial(x)))
    c2 = MB.convert_basis(full, MB.algebra_element(x^0))
    @test a * c1 == a * c2
end

@testset "Coefficients of zero" begin
    @polyvar x y[1:2]
    basis = MB.SubBasis{MB.Chebyshev}(MP.monomials(y, 0:2))
    # The Chebyshev polynomial `x` vanishes when `x` is substituted by zero
    p = polynomial(MB.FullBasis{MB.Chebyshev}([x])[[1]])(x => zeros(1, 2) * y)
    @test iszero(p)
    @test iszero(coefficients(p, basis))
end

@testset "Orthogonal" begin
    orthogonal_test(
        MB.Chebyshev,
        x -> [1, x, 2x^2 - 1, 4x^3 - 3x, 8x^4 - 8x^2 + 1],
        true,
    )
    univ_orthogonal_test(
        MB.Chebyshev,
        i -> π * (1 / 2 + (0^i) / 2);
        atol = 1e-12,
    )
    orthogonal_test(
        MB.ChebyshevSecondKind,
        x -> [1, 2x, 4x^2 - 1, 8x^3 - 4x, 16x^4 - 12x^2 + 1],
        true,
    )

    univ_orthogonal_test(MB.ChebyshevSecondKind, i -> π / 2; atol = 1e-12)
end

@testset "API degree = $degree" for degree in 0:3
    api_test(MB.Chebyshev, degree)
    api_test(MB.ChebyshevSecondKind, degree)
end

@testset "Coefficients" begin
    coefficient_test(
        MB.Chebyshev,
        reverse([
            0.0625,
            0.0625,
            0.0625,
            -0.25,
            0.0625,
            -0.3125,
            -0.3125,
            0.625,
        ]),
    )
    coefficient_test(
        MB.ChebyshevSecondKind,
        reverse([
            0.015625,
            0.015625,
            0.015625,
            -0.09375,
            0.015625,
            -0.109375,
            -0.109375,
            0.875,
        ]),
    )
end

@testset "Exact conversion" begin
    @polyvar x
    full = MB.FullBasis{MB.Chebyshev}([x])
    mono = MB.FullBasis{MB.Monomial}([x])
    for p in (3x^2 + 1, (1 // 3) * x^2 + 1 // 7, (big(1) // 3) * x^4)
        @test MB.convert_basis(mono, MB.convert_basis(full, p)) == p
    end
    model = JuMP.GenericModel{BigFloat}()
    JuMP.@variable(model, v)
    @test MB._matrix_eltype(typeof(1 * v)) == BigFloat
    @test MB._matrix_eltype(MOI.ScalarAffineFunction{BigFloat}) == BigFloat
    @test MB._matrix_eltype(MOI.ScalarQuadraticFunction{BigFloat}) == BigFloat
    @test_throws ErrorException MB._matrix_eltype(Vector{Int})
    # `x^2 = (T_0 + T_2) / 2`
    q = SA.coeffs(MB.convert_basis(full, v * x^2 + 1))
    @test JuMP.isequal_canonical(q[[0]], v / 2 + 1)
    @test JuMP.isequal_canonical(q[[2]], v / 2)
end

@testset "Cross-algebra adjoint vs transformation_to" begin
    @polyvar x
    monos = MP.monomials(x, 0:3)
    mono_sub = MB.SubBasis{MB.Monomial}(monos)
    cheby_sub = MB.SubBasis{MB.Chebyshev}(monos)
    A = Matrix(MB.transformation_to(cheby_sub, mono_sub))
    cfs_cheby = collect(1.0:length(cheby_sub))
    @test collect(SA.coeffs(cfs_cheby, cheby_sub, mono_sub)) ≈ A * cfs_cheby
    f_mono = collect(1.0:length(mono_sub))
    @test collect(SA.adjoint_coeffs(f_mono, cheby_sub, mono_sub)) ≈ A' * f_mono
    Ainv = inv(A)
    g_cheby = collect(1.0:length(cheby_sub))
    @test collect(SA.adjoint_coeffs(g_cheby, mono_sub, cheby_sub)) ≈
          Ainv' * g_cheby
end

@testset "Multivariate products" begin
    @polyvar x y
    basis = MB.SubBasis{MB.Chebyshev}(MP.monomials([x, y], 0:3))
    for i in eachindex(basis), j in eachindex(basis)
        a = (1 // 1) * MB.algebra_element(basis[i])
        b = (1 // 1) * MB.algebra_element(basis[j])
        @test MP.polynomial(a * b) == MP.polynomial(a) * MP.polynomial(b)
    end
end
