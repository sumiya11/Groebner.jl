# This file is a part of Groebner.jl. License is GNU GPL v2.

# The sequence of lucky prime candidates is decreasing and deterministic.
# Make sure this number is at most 31 bits to be able to use signed ints.
const FIRST_LUCKY_PRIME_CANDIDATE = Int64(2)^31 - 1

const RANDOM_PRIME_LB = 2^29
const RANDOM_PRIME_UB = 2^30

mutable struct ModularState{T1 <: CoeffZZ, T2 <: CoeffQQ, T3}
    gb_coeffs_zz::Vector{Vector{T1}}
    gb_coeffs_qq::Vector{Vector{T2}}
    gb_coeffs_ff_all::Vector{Vector{Vector{T3}}}

    gen_coeffs_zz::Vector{Vector{T1}}

    modulo::BigInt
    current_prime::UInt64
    used_primes::Vector{UInt64}

    crt_mask::Vector{BitVector}
    ratrec_mask::Vector{BitVector}

    changematrix_coeffs_ff_all::Vector{Vector{Vector{Vector{T3}}}}
    changematrix_coeffs_zz::Vector{Vector{Vector{T1}}}
    changematrix_coeffs_qq::Vector{Vector{Vector{T2}}}

    # The lift of the basis by RationalReconstruction.jl: per polynomial, the chain
    # of the denominators found and the last coefficient still open
    lift_chains::RationalReconstruction.Chains
    lift_open::Vector{Int}

    function ModularState{T1, T2, T3}(
        coeffs_zz::Vector{Vector{T1}}
    ) where {T1 <: CoeffZZ, T2 <: CoeffQQ, T3 <: CoeffZp}
        new(
            Vector{Vector{T1}}(),
            Vector{Vector{T2}}(),
            Vector{Vector{Vector{T3}}}(),
            coeffs_zz,
            BigInt(),
            UInt64(FIRST_LUCKY_PRIME_CANDIDATE),
            Vector{UInt64}(),
            Vector{BitVector}(),
            Vector{BitVector}(),
            Vector{Vector{Vector{Vector{T3}}}}(),
            Vector{Vector{Vector{T1}}}(),
            Vector{Vector{Vector{T2}}}(),
            RationalReconstruction.Chains(0),
            Int[]
        )
    end
end

###
# Prime number selection

function modular_accept_prime(state::ModularState, prime::UInt64)
    p = BigInt(prime)
    buf = BigInt()
    @inbounds for coeffs in state.gen_coeffs_zz
        c = coeffs[1]
        if Base.GMP.MPZ.cmp_ui(Base.GMP.MPZ.tdiv_r!(buf, c, p), 0) == 0
            return false
        end
        c = coeffs[end]
        if Base.GMP.MPZ.cmp_ui(Base.GMP.MPZ.tdiv_r!(buf, c, p), 0) == 0
            return false
        end
    end
    true
end

function modular_next_prime!(state::ModularState)
    prime = Primes.prevprime(state.current_prime - 1)
    while !modular_accept_prime(state, prime)
        prime = Primes.prevprime(prime - 1)
    end
    state.current_prime = prime
    prime
end

function modular_random_prime(state::ModularState, rng::AbstractRNG)
    lb, ub = RANDOM_PRIME_LB, RANDOM_PRIME_UB
    while true
        candidate = rand(rng, lb:ub) % UInt64
        !modular_accept_prime(state, candidate) && continue
        Primes.isprime(candidate) && return UInt64(candidate)
    end
    UInt64(0)
end

###
# Other stuff

function modular_witness_set(
    gb_coeffs::Vector{Vector{C}},
    params::AlgorithmParameters
) where {C <: Coeff}
    witness_set = Vector{Tuple{Int, Int}}(undef, length(gb_coeffs))
    rng = params.rng
    k = 1
    @inbounds for i in 1:length(gb_coeffs)
        l = length(gb_coeffs[i])
        isone(l) && continue
        nl = max(floor(Int, log2(l)) - 1, 1)
        while k + nl + 1 > length(witness_set)
            resize!(witness_set, 2 * length(witness_set))
        end
        for j in 1:nl
            witness_set[k] = (i, rand(rng, 2:l))
            k += 1
        end
        witness_set[k] = (i, l)
        k += 1
    end
    resize!(witness_set, k - 1)
    unique!(witness_set)
    witness_set
end

function common_denominator!(den::BigInt, coeffs::Vector{T}) where {T <: CoeffQQ}
    Base.GMP.MPZ.set_si!(den, 1)
    @inbounds for i in 1:length(coeffs)
        c = coeffs[i]
        Base.GMP.MPZ.lcm!(den, denominator(c))
    end
    den
end

function _clear_denominators!(coeffs_qq::Vector{Vector{T}}) where {T <: CoeffQQ}
    coeffs_zz = [[BigInt(0) for _ in 1:length(c)] for c in coeffs_qq]
    den, buf = BigInt(), BigInt()
    @inbounds for i in 1:length(coeffs_qq)
        @invariant length(coeffs_zz[i]) == length(coeffs_qq[i])
        den = common_denominator!(den, coeffs_qq[i])
        for j in 1:length(coeffs_qq[i])
            num = numerator(coeffs_qq[i][j])
            Base.GMP.MPZ.tdiv_q!(buf, den, denominator(coeffs_qq[i][j]))
            Base.GMP.MPZ.mul!(coeffs_zz[i][j], num, buf)
        end
    end
    coeffs_zz
end

function clear_denominators!(basis::Basis{T}; deepcopy=false) where {T <: CoeffQQ}
    coeffs_zz = _clear_denominators!(basis.coeffs)
    if deepcopy
        basis_deep_copy_with_new_coeffs(basis, coeffs_zz)
    else
        basis_shallow_copy_with_new_coeffs(basis, coeffs_zz)
    end
end

function bigint_mod_p!(buf::BigInt, x::BigInt, prime::Unsigned, prime_big::BigInt)
    if Base.GMP.MPZ.cmp_ui(x, 0) < 0
        Base.GMP.MPZ.fdiv_q!(buf, x, prime_big)
        Base.GMP.MPZ.neg!(buf)
        Base.GMP.MPZ.mul_ui!(buf, prime)
        Base.GMP.MPZ.add!(x, buf)
    end
    Base.GMP.MPZ.tdiv_r!(buf, x, prime_big)
    buf
end

function modular_reduce_mod_p!(
    ring::PolyRing,
    coeffs_zz::Vector{Vector{T1}},
    prime::T2
) where {T1 <: CoeffZZ, T2 <: CoeffZp}
    coeffs_ff = [Vector{CoeffModular}(undef, length(c)) for c in coeffs_zz]
    p = BigInt()
    buf = BigInt()
    c = BigInt()
    Base.GMP.MPZ.set_ui!(p, prime)
    @inbounds for i in 1:length(coeffs_zz)
        cfs_zz_i = coeffs_zz[i]
        for j in 1:length(cfs_zz_i)
            Base.GMP.MPZ.set!(c, cfs_zz_i[j])
            bigint_mod_p!(buf, c, prime, p)
            coeffs_ff[i][j] = CoeffModular(buf)
        end
    end
    ring_ff = PolyRing(ring.nvars, ring.ord, UInt(prime), :zp)
    ring_ff, coeffs_ff
end

function modular_reduce_mod_p!(
    ring::PolyRing,
    basis::Basis{T1},
    prime::T2;
    deepcopy=true
) where {T1 <: CoeffZZ, T2 <: CoeffZp}
    ring_ff, coeffs_ff = modular_reduce_mod_p!(ring, basis.coeffs, prime)
    new_basis = if deepcopy
        basis_deep_copy_with_new_coeffs(basis, coeffs_ff)
    else
        basis_shallow_copy_with_new_coeffs(basis, coeffs_ff)
    end
    ring_ff, new_basis
end

function modular_reduce_mod_p_in_batch!(
    ring::PolyRing,
    basis::Basis{C},
    prime_xn::NTuple{N, T}
) where {C, N, T}
    coeffs_zz = basis.coeffs
    coeffs_ff_xn = [Vector{CompositeNumber{N, T}}(undef, length(c)) for c in coeffs_zz]

    p = BigInt()
    buf = BigInt()
    xn = map(_ -> BigInt(0), 1:N)
    c = BigInt()
    prime_big_xn = map(BigInt, prime_xn)

    @inbounds for i in 1:length(coeffs_zz)
        cfs_zz_i = coeffs_zz[i]
        for j in 1:length(cfs_zz_i)
            for k in 1:N
                Base.GMP.MPZ.set!(xn[k], cfs_zz_i[j])
            end
            data = ntuple(k -> T(bigint_mod_p!(buf, xn[k], UInt(prime_xn[k]), prime_big_xn[k])), N)
            coeffs_ff_xn[i][j] = CompositeNumber{N, T}(data)
        end
    end
    ring_ff_Nx = PolyRing(ring.nvars, ring.ord, CompositeNumber{N, T}(prime_xn), :zp)
    basis_ff_Nx = basis_deep_copy_with_new_coeffs(basis, coeffs_ff_xn)

    ring_ff_Nx, basis_ff_Nx
end

function modular_prepare!(state::ModularState)
    gb_coeffs = state.gb_coeffs_ff_all[1]
    resize!(state.gb_coeffs_zz, length(gb_coeffs))
    resize!(state.gb_coeffs_qq, length(gb_coeffs))
    resize!(state.crt_mask, length(gb_coeffs))
    resize!(state.ratrec_mask, length(gb_coeffs))

    @inbounds for i in 1:length(gb_coeffs)
        state.gb_coeffs_zz[i] = [zero(BigInt) for _ in 1:length(gb_coeffs[i])]
        state.gb_coeffs_qq[i] = [zero(Rational{BigInt}) for _ in 1:length(gb_coeffs[i])]
        state.crt_mask[i] = falses(length(gb_coeffs[i]))
        state.ratrec_mask[i] = falses(length(gb_coeffs[i]))
    end
    modular_lift_reset!(state)

    nothing
end

# Forgets the coefficients lifted so far.
function modular_lift_reset!(state::ModularState)
    gb_coeffs = state.gb_coeffs_ff_all[1]
    state.lift_chains = RationalReconstruction.Chains(length(gb_coeffs))
    state.lift_open = [length(c) for c in gb_coeffs]
    nothing
end

# Where on, the basis over Q (learn and apply) is returned as integers over one denominator
# per element, the element times it (RationalReconstruction's integers mode, as grobx does)
const _INTEGERS = Ref(false)

# RationalReconstruction's FLINT tree stores moduli as 64-bit limbs.
const _LIFT_CRT = Sys.WORD_SIZE == 32 ? :garner : :tree

# Lifts the coefficients of the basis from its images modulo the primes used but the
# last, a coefficient being kept only where it reduces to its image modulo the last.
# Each polynomial keeps the chain of the denominators found; MQRR (Monagan 2004)
# reconstructs a coefficient over the chain. Returns whether every coefficient is lifted.
@timeit _TIMER function modular_lift_basis!(state::ModularState, tasks::Int)
    w = length(state.used_primes)
    w < 2 && return false
    prime = state.used_primes[w]
    witness = state.gb_coeffs_ff_all[w]
    moduli = view(state.used_primes, 1:(w - 1))
    state.modulo = prod(BigInt, moduli)
    RationalReconstruction.crt_and_ratrec!(
        state.gb_coeffs_qq,
        state.gb_coeffs_zz,
        view(state.gb_coeffs_ff_all, 1:(w - 1)),
        moduli,
        state.lift_open,
        state.lift_chains,
        (i, j, c) -> RationalReconstruction.fits(c, witness[i][j], prime);
        ntasks=tasks,
        crt=_LIFT_CRT
    )
end

###
# Lifting change matrix

function modular_ratrec_full_changematrix!(state::ModularState)
    @inbounds for i in 1:length(state.changematrix_coeffs_zz)
        flag = ratrec_vec_full!(
            state.changematrix_coeffs_qq[i],
            state.changematrix_coeffs_zz[i],
            state.modulo,
            [
                falses(length(state.changematrix_coeffs_qq[i][j])) for
                j in 1:length(state.changematrix_coeffs_qq[i])
            ]
        )
        !flag && return flag
    end
    true
end

function modular_crt_full_changematrix!(state::ModularState)
    if isempty(state.changematrix_coeffs_zz)
        coeffs_ff = state.changematrix_coeffs_ff_all[1]
        resize!(state.changematrix_coeffs_zz, length(coeffs_ff))
        resize!(state.changematrix_coeffs_qq, length(coeffs_ff))
        @inbounds for i in 1:length(coeffs_ff)
            state.changematrix_coeffs_zz[i] = Vector{Vector{BigInt}}(undef, length(coeffs_ff[i]))
            state.changematrix_coeffs_qq[i] =
                Vector{Vector{Rational{BigInt}}}(undef, length(coeffs_ff[i]))
            for j in 1:length(coeffs_ff[i])
                state.changematrix_coeffs_zz[i][j] = [BigInt(0) for _ in 1:length(coeffs_ff[i][j])]
                state.changematrix_coeffs_qq[i][j] =
                    [Rational{BigInt}(1) for _ in 1:length(coeffs_ff[i][j])]
            end
        end
    end

    @inbounds for i in 1:length(state.changematrix_coeffs_zz)
        modulo = BigInt()
        crt_vec_full!(
            state.changematrix_coeffs_zz[i],
            modulo,
            [state.changematrix_coeffs_ff_all[ell][i] for ell in 1:length(state.used_primes)],
            state.used_primes,
            [
                falses(length(state.changematrix_coeffs_ff_all[1][i][j])) for
                j in 1:length(state.changematrix_coeffs_ff_all[1][i])
            ]
        )
    end
end

@timeit _TIMER function modular_lift_changematrix_check!(
    state::ModularState,
    ring::PolyRing,
    input_zz::Basis,
    gb_ff::Basis,
    input_permutation::Vector{Int},
    changematrix_monoms::Vector{Vector{Vector{M}}},
    hashtable::MonomialHashtable{M},
    params::AlgorithmParameters
) where {M <: Monom}
    prime = modular_random_prime(state, params.rng)
    prime_big = BigInt(prime)
    while any(c -> iszero(mod(denominator(c), prime_big)), Iterators.flatten(state.gb_coeffs_qq)) ||
        any(
            c -> iszero(mod(denominator(c), prime_big)),
            Iterators.flatten(Iterators.flatten(state.changematrix_coeffs_qq))
        )
        prime = modular_random_prime(state, params.rng)
        prime_big = BigInt(prime)
    end

    _, input_ff = modular_reduce_mod_p!(ring, input_zz, prime, deepcopy=true)

    @invariant gb_ff.n_nonredundant == length(state.gb_coeffs_qq) == length(changematrix_monoms)
    @invariant length(input_permutation) == input_ff.n_filled
    @invariant length(changematrix_monoms) == length(state.changematrix_coeffs_qq)

    # The input basis is sorted internally, while change-matrix columns refer
    # to the original input order.
    inverse_input_permutation = invperm(input_permutation)
    @inbounds for row_idx in 1:length(changematrix_monoms)
        residual = Dict{MonomId, CoeffModular}()

        gb_idx = gb_ff.nonredundant_indices[row_idx]
        for (monom_id, coeff) in zip(gb_ff.monoms[gb_idx], state.gb_coeffs_qq[row_idx])
            coeff_mod_p = CoeffModular(
                mod(numerator(coeff) * invmod(denominator(coeff), prime_big), prime_big)
            )
            coeff_mod_p = iszero(coeff_mod_p) ? coeff_mod_p : prime - coeff_mod_p
            residual[monom_id] =
                mod(get(residual, monom_id, zero(CoeffModular)) + coeff_mod_p, prime)
            iszero(residual[monom_id]) && delete!(residual, monom_id)
        end

        for column_idx in 1:length(changematrix_monoms[row_idx])
            input_idx = inverse_input_permutation[column_idx]
            matrix_monoms = changematrix_monoms[row_idx][column_idx]
            matrix_coeffs = state.changematrix_coeffs_qq[row_idx][column_idx]
            input_monoms = input_ff.monoms[input_idx]
            input_coeffs = input_ff.coeffs[input_idx]
            hashtable_resize_if_needed!(hashtable, length(matrix_monoms) * length(input_monoms))

            for (matrix_monom, matrix_coeff) in zip(matrix_monoms, matrix_coeffs)
                matrix_coeff_mod_p = CoeffModular(
                    mod(
                        numerator(matrix_coeff) * invmod(denominator(matrix_coeff), prime_big),
                        prime_big
                    )
                )
                for (input_monom_id, input_coeff) in zip(input_monoms, input_coeffs)
                    input_monom = hashtable.monoms[input_monom_id]
                    product = monom_product!(monom_copy(matrix_monom), matrix_monom, input_monom)
                    product_id = hashtable_insert!(hashtable, product)
                    coeff_mod_p = mod(matrix_coeff_mod_p * input_coeff, prime)
                    residual[product_id] =
                        mod(get(residual, product_id, zero(CoeffModular)) + coeff_mod_p, prime)
                    iszero(residual[product_id]) && delete!(residual, product_id)
                end
            end
        end

        !isempty(residual) && return false
    end
    true
end

### 
# Checking modular lifts in modular computation

@timeit _TIMER function modular_lift_check!(
    state::ModularState,
    ring::PolyRing,
    basis_qq::Basis,
    basis_zz::Basis,
    basis_ff::Basis,
    hashtable::MonomialHashtable,
    params::AlgorithmParameters;
    heuristic::Bool=params.heuristic_check
)
    # First we check the size of the coefficients with a heuristic
    if heuristic
        if !modular_lift_heuristic_check(state.gb_coeffs_qq, state.modulo)
            return false
        end
    end

    # Then check that a basis is also a basis modulo a prime
    if params.randomized_check
        if !modular_lift_randomized_check!(state, ring, basis_zz, basis_ff, hashtable, params)
            return false
        end
    end

    # Finally we check over the rationals
    if params.certify_check
        return modular_lift_certify_check!(state, ring, basis_qq, basis_ff, hashtable, params)
    end

    true
end

# Heuristic bound on the size of coefficients of the basis.
threshold_in_heuristic_check(num::BigInt, den::BigInt, modsz::Int) =
    1.10 * (Base.GMP.MPZ.sizeinbase(num, 2) + Base.GMP.MPZ.sizeinbase(den, 2)) >= modsz

# Checks that 
#   ln(num) + ln(den) < C ln(modulo)
# for all coefficients of form num/den
@timeit _TIMER function modular_lift_heuristic_check(
    table_qq::Vector{Vector{T}},
    modulo::BigInt
) where {T <: CoeffQQ}
    modsz = Base.GMP.MPZ.sizeinbase(modulo, 2)
    @inbounds for i in 1:length(table_qq)
        for j in 1:length(table_qq[i])
            n = numerator(table_qq[i][j])
            d = denominator(table_qq[i][j])
            threshold_in_heuristic_check(n, d, modsz) && return false
        end
    end
    true
end

@timeit _TIMER function modular_lift_heuristic_check_partial(
    table_qq::Vector{Vector{T}},
    modulo::BigInt,
    witness_set::Vector{Tuple{Int, Int}}
) where {T <: CoeffQQ}
    modsz = Base.GMP.MPZ.sizeinbase(modulo, 2)
    @inbounds for k in 1:length(witness_set)
        i, j = witness_set[k]
        n = numerator(table_qq[i][j])
        d = denominator(table_qq[i][j])
        threshold_in_heuristic_check(n, d, modsz) && return false
    end
    true
end

# !!! note that this function may modify the given hashtable!
# n/d mod p for each coefficient, the polynomials shared among tasks; nothing where p divides
# a denominator
function _check_coeffs_mod_p(qq::Vector{Vector{T}}, prime, tasks::Int) where {T <: CoeffQQ}
    p = UInt64(prime)
    out = [Vector{CoeffModular}(undef, length(c)) for c in qq]
    bad = Threads.Atomic{Bool}(false)
    n = length(qq)
    nt = max(1, min(tasks, n))
    @sync for t in 1:nt
        Threads.@spawn _check_coeffs_mod_p_part!(out, qq, p, t:nt:n, bad)
    end
    bad[] ? nothing : out
end

function _check_coeffs_mod_p_part!(out, qq, p::UInt64, range, bad)
    @inbounds for i in range
        c, o = qq[i], out[i]
        for j in eachindex(c)
            num = UInt64(_fdiv_ui(numerator(c[j]), p))
            d = denominator(c[j])
            if isone(d)
                o[j] = CoeffModular(num)
            else
                dp = UInt64(_fdiv_ui(d, p))
                iszero(dp) && (bad[] = true; return nothing)
                o[j] = CoeffModular(mod(widemul(num, invmod(dp, p)), p))
            end
        end
    end
    nothing
end

@timeit _TIMER function modular_lift_randomized_check!(
    state::ModularState,
    ring::PolyRing,
    input_zz::Basis,
    gb_ff::Basis,
    hashtable::MonomialHashtable,
    params::AlgorithmParameters
)
    checks = 1
    for _ in 1:checks
        prime = modular_random_prime(state, params.rng)
        ring_ff, input_ff = modular_reduce_mod_p!(ring, input_zz, prime, deepcopy=true)
        # TODO: do we really need to re-scale things to be fraction-free?
        # the basis is made monic below: each coefficient n/d reduced on its own, by tasks
        cf = _check_coeffs_mod_p(state.gb_coeffs_qq, prime, params.tasks)
        if cf === nothing
            gb_coeffs_zz = _clear_denominators!(state.gb_coeffs_qq)
            gb_zz = basis_deep_copy_with_new_coeffs(gb_ff, gb_coeffs_zz)
            ring_ff, gb_ff = modular_reduce_mod_p!(ring, gb_zz, prime, deepcopy=false)
        else
            gb_ff = basis_deep_copy_with_new_coeffs(gb_ff, cf)
        end
        arithmetic = select_arithmetic(CoeffModular, prime, :auto, false)
        basis_make_monic!(gb_ff, arithmetic, params.changematrix)
        # Check that some polynomial is not reduced to zero
        f4_normalform!(ring_ff, gb_ff, input_ff, hashtable, arithmetic)
        for i in 1:(input_ff.n_processed)
            if !isempty(input_ff.coeffs[i])
                return false
            end
        end
        # Check that the basis is a groebner basis
        pairset = pairset_initialize(typeof(monom_totaldeg(hashtable.monoms[1])))
        # TODO: accessing fields in this way is not very nice.
        gb_ff.n_processed = 0
        gb_ff.n_nonredundant = 0
        params = struct_update(
            AlgorithmParameters,
            params,
            (linalg=LinearAlgebra(:randomized, :sparse), arithmetic=arithmetic)
        )
        if !f4_isgroebner!(ring_ff, gb_ff, pairset, hashtable, params)
            return false
        end
    end
    true
end

@timeit _TIMER function modular_lift_certify_check!(
    state::ModularState,
    ring::PolyRing,
    input_qq::Basis,
    gb_ff::Basis,
    hashtable::MonomialHashtable,
    params::AlgorithmParameters
)
    gb_qq = basis_deep_copy_with_new_coeffs(gb_ff, state.gb_coeffs_qq)
    ring_qq = PolyRing(ring.nvars, ring.ord, 0, :qq)
    input_qq = basis_deepcopy(input_qq)
    # Check that some polynomial is not reduced to zero
    f4_normalform!(ring_qq, gb_qq, input_qq, hashtable, params.arithmetic)
    for i in 1:(input_qq.n_processed)
        if !isempty(input_qq.coeffs[i])
            return false
        end
    end
    # Check that the basis is a groebner basis
    pairset = pairset_initialize(typeof(monom_totaldeg(hashtable.monoms[1])))
    # TODO: accessing fields in this way is not very nice.
    gb_qq.n_processed = 0
    gb_qq.n_nonredundant = 0
    if !f4_isgroebner!(ring_qq, gb_qq, pairset, hashtable, params)
        return false
    end
    true
end
