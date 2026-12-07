# This file is a part of Groebner.jl. License is GNU GPL v2.

###
# Backend for `groebner`

# polynomials => polynomials
function groebner0(polynomials::AbstractVector, options::KeywordArguments)
    isempty(polynomials) && throw(DomainError("Empty input."))
    ring, monoms, coeffs, options = io_convert_polynomials_to_ir(polynomials, options)
    gb_monoms, gb_coeffs = _groebner1(ring, monoms, coeffs, options)
    result = io_convert_ir_to_polynomials(ring, polynomials, gb_monoms, gb_coeffs, options)
    result
end

# (exponent vectors, coefficients) => (exponent vectors, coefficients)
function groebner1(
    ring::PolyRing,
    monoms::Vector{Vector{Vector{I}}},
    coeffs::Vector{Vector{C}},
    options::KeywordArguments
) where {I <: Integer, C <: Coeff}
    ring, monoms, coeffs = ir_ensure_valid(ring, monoms, coeffs)
    _groebner1(ring, monoms, coeffs, options)
end

_info_possible_overflow() = @info(
    """Possible overflow of exponent vector detected.
    Restarting with at least 32 bits per exponent.""",
    maxlog = 1
)

function _groebner1(
    ring::PolyRing,
    monoms::Vector{Vector{Vector{I}}},
    coeffs::Vector{Vector{C}},
    options::KeywordArguments
) where {I <: Integer, C <: Coeff}
    try
        params = AlgorithmParameters(ring, options)
        return __groebner1(ring, monoms, coeffs, params)
    catch err
        if isa(err, MonomialDegreeOverflow)
            _info_possible_overflow()
            params = AlgorithmParameters(ring, options; hint=:large_exponents)
            return __groebner1(ring, monoms, coeffs, params)
        else
            # Something bad happened.
            rethrow(err)
        end
    end
end

function __groebner1(
    ring::PolyRing,
    monoms::Vector{Vector{Vector{I}}},
    coeffs::Vector{Vector{C}},
    params::AlgorithmParameters
) where {I <: Integer, C <: Coeff}
    @invariant ir_is_valid(ring, monoms, coeffs)
    _, ring2, monoms2, coeffs2 = ir_convert_ir_to_internal(ring, monoms, coeffs, params)
    gb_monoms2, gb_coeffs2 = groebner2(ring2, monoms2, coeffs2, params)
    gb_monoms, gb_coeffs = ir_convert_internal_to_ir(ring2, gb_monoms2, gb_coeffs2, params)
    gb_monoms, gb_coeffs
end

# internal structs => internal structs
function groebner2(
    ring::PolyRing,
    monoms::Vector{Vector{M}},
    coeffs::Vector{Vector{C}},
    params::AlgorithmParameters
) where {M <: Monom, C <: Coeff}
    _monoms = filter(!isempty, monoms)
    _coeffs = filter(!isempty, coeffs)
    if isempty(_monoms)
        return [monoms[1]], [coeffs[1]]
    end
    monoms, coeffs = _monoms, _coeffs

    if params.homogenize
        _, ring, monoms, coeffs, params = homogenize_generators(ring, monoms, coeffs, params)
    end

    gb_monoms, gb_coeffs = _groebner2(ring, monoms, coeffs, params)

    if params.homogenize
        ring, gb_monoms, gb_coeffs, params =
            dehomogenize_generators(ring, gb_monoms, gb_coeffs, params)
        if params.reduced
            gb_monoms, gb_coeffs = _groebner2(ring, gb_monoms, gb_coeffs, params)
        end
    end

    gb_monoms, gb_coeffs
end

###
# Groebner basis over Z_p. Calls F4 directly.

function _groebner2(
    ring::PolyRing,
    monoms::Vector{Vector{M}},
    coeffs::Vector{Vector{C}},
    params::AlgorithmParameters
) where {M <: Monom, C <: CoeffZp}
    check_params = if params.certify_check
        struct_update(AlgorithmParameters, params, (linalg=LinearAlgebra(:deterministic, :sparse),))
    else
        params
    end
    while true
        basis, pairset, hashtable = f4_initialize_structs(ring, monoms, coeffs, params)
        f4!(ring, basis, pairset, hashtable, params)
        if !params.certify_check ||
           f4_isgroebner_after_f4!(ring, basis, pairset, hashtable, check_params)
            return basis_export_data(basis, hashtable)
        end
    end
end

###
# Groebner basis over generic field. Calls F4 directly.

function _groebner2(
    ring::PolyRing,
    monoms::Vector{Vector{M}},
    coeffs::Vector{Vector{C}},
    params::AlgorithmParameters
) where {M <: Monom, C <: CoeffGeneric}
    basis, pairset, hashtable = f4_initialize_structs(ring, monoms, coeffs, params)
    f4!(ring, basis, pairset, hashtable, params)
    gbmonoms, gbcoeffs = basis_export_data(basis, hashtable)
    gbmonoms, gbcoeffs
end

###
# Groebner basis over Q.

# GB over the rationals uses modular computation.
function _groebner2(
    ring::PolyRing,
    monoms::Vector{Vector{M}},
    coeffs::Vector{Vector{C}},
    params::AlgorithmParameters
) where {M <: Monom, C <: CoeffQQ}
    if params.modular_strategy === :learn_and_apply
        _groebner_learn_and_apply(ring, monoms, coeffs, params)
    else
        @assert params.modular_strategy === :classic_modular
        _groebner_classic_modular(ring, monoms, coeffs, params)
    end
end

###
# Learn & Apply startegy

# The next batch is a multiple of the previous ones
function get_next_batch(
    primes_used::Int,
    prev_batch::Int,
    batch_scaling::Float64,
    composite::Int,
    tasks::Int
)
    new_batch = max(composite, round(Int, primes_used * batch_scaling))
    new_batch = align_up(new_batch, composite * tasks)
    max(new_batch, prev_batch)
end

@timeit _TIMER function _groebner_guess_lucky_prime(
    state::ModularState,
    ring::PolyRing,
    basis_zz::Basis,
    pairset::Pairset,
    hashtable::MonomialHashtable{M},
    params::AlgorithmParameters
) where {M <: Monom}
    prime_1 = modular_random_prime(state, params.rng)
    ring_ff_1, basis_ff_1 = modular_reduce_mod_p!(ring, basis_zz, prime_1, deepcopy=true)
    params_zp = param_mod_p(params, prime_1)
    f4!(ring_ff_1, basis_ff_1, pairset, hashtable, params_zp)

    prime_2 = modular_random_prime(state, params.rng)
    ring_ff_2, basis_ff_2 = modular_reduce_mod_p!(ring, basis_zz, prime_2, deepcopy=true)
    params_zp = param_mod_p(params, prime_2)
    f4!(ring_ff_2, basis_ff_2, pairset, hashtable, params_zp)

    if basis_ff_1.monoms == basis_ff_2.monoms
        return prime_1
    end

    prime_3 = modular_random_prime(state, params.rng)
    ring_ff_3, basis_ff_3 = modular_reduce_mod_p!(ring, basis_zz, prime_3, deepcopy=true)
    params_zp = param_mod_p(params, prime_3)
    f4!(ring_ff_3, basis_ff_3, pairset, hashtable, params_zp)

    if basis_ff_1.monoms == basis_ff_3.monoms
        return prime_1
    elseif basis_ff_2.monoms == basis_ff_3.monoms
        return prime_2
    else
        throw("Cannot find a lucky prime. Groebner.jl gives up.")
    end

    prime_1
end

###
# Learn & Apply strategy

# The input modulo the prime p < 2^31, with UInt32 coefficients where u32.
function _reduce_mod_p_maybe_u32(ring, basis_zz, p, u32::Bool)
    ring_ff, basis_ff = modular_reduce_mod_p!(ring, basis_zz, p, deepcopy=true)
    u32 || return ring_ff, basis_ff
    ring_ff, basis_deep_copy_with_new_coeffs(basis_ff, [UInt32.(c) for c in basis_ff.coeffs])
end

# x mod p for p < 2^64, x of any sign (GMP's mpz_fdiv_ui)
_fdiv_ui(x::BigInt, p::UInt64) =
    ccall((:__gmpz_fdiv_ui, Base.GMP.libgmp), Culong, (Ref{BigInt}, Culong), x, p)

# The coefficients of the input modulo p written into the buffer of the trace, in UInt32.
function _reduce_input_in_place!(trace, basis_zz, p::UInt64)
    @inbounds for i in 1:(trace.input_basis.n_filled)
        src, dst = basis_zz.coeffs[i], trace.buf_basis.coeffs[i]
        for j in eachindex(src)
            dst[j] = UInt32(_fdiv_ui(src[j], p))
        end
    end
    nothing
end

_param_mod_p_maybe_u32(params, p, u32::Bool) =
    u32 ? param_mod_p(params, UInt32(p), using_wide_type_for_coeffs=false) : param_mod_p(params, p)

function _groebner_learn_and_apply(
    ring::PolyRing,
    monoms::Vector{Vector{M}},
    coeffs::Vector{Vector{C}},
    params::AlgorithmParameters
) where {M <: Monom, C <: CoeffQQ}
    # The multi-modular loop of RationalReconstruction.jl: a learn at a prime, applies at the
    # next ones (a prime at a time in UInt32 with composite = 1, else by blocks of composite
    # numbers), on `tasks` copies of the trace, the next turn computed while the current one
    # is lifted. An apply that fails gives an image of another shape: where most of a turn does,
    # the learn prime was unlucky and the learn is made again at another prime.
    composite, tasks = params.composite, params.tasks
    u32 = composite == 1
    basis, pairset, hashtable, permutation =
        f4_initialize_structs(ring, monoms, coeffs, params, make_monic=false)
    basis_zz = clear_denominators!(basis, deepcopy=false)
    state = ModularState{BigInt, C, UInt32}(basis_zz.coeffs)
    pristine = deepcopy((pairset, hashtable))
    learnt = Ref{Any}(nothing)
    shape = Ref{Any}(nothing)
    last_rejected = Ref{Union{Nothing, Vector{Vector{C}}}}(nothing)
    relearn = Threads.Atomic{Bool}(false)
    failed = (nothing, nothing)
    CN = CompositeNumber{composite, Int32}
    capture_lock = ReentrantLock()
    shared = Ref{Any}(nothing)
    abort = Threads.Atomic{Bool}(false)

    function learn(p)
        shared[] = nothing
        modular_accept_prime(state, p) || return nothing
        last_rejected[] = nothing
        relearn[] = false
        ps, ht = deepcopy(pristine)
        ring_ff, basis_ff = _reduce_mod_p_maybe_u32(ring, basis_zz, p, u32)
        params_zp = _param_mod_p_maybe_u32(params, p, u32)
        trace = trace_initialize(ring_ff, basis_ff, ht, permutation, params_zp)
        f4_learn!(trace, ps, params_zp)
        learnt[] = (trace, ring_ff, ht)
        shape[] = map(length, trace.gb_basis.coeffs)
        tr = u32 ? trace : trace_copy(trace, PolynomialRepresentation(M, CN, false), CN)
        # Match the scalar or unpacked composite images so CRT specializes on one residue type.
        residue_type = u32 ? UInt32 : Int32
        tr, (shape[], [residue_type.(c) for c in trace.gb_basis.coeffs])
    end

    function apply(tr, ps)
        relearn[] && return fill(failed, length(ps))
        if u32
            p = ps[1]
            modular_accept_prime(state, p) || return [nothing]
            # the input reduced modulo p straight into the buffer, kept from one apply to the
            # next (the replay needs it)
            _reduce_input_in_place!(tr, basis_zz, p)
            tr.ring = PolyRing(ring.nvars, ring.ord, UInt(p), :zp)
            if !apply_shared!(tr, _param_mod_p_maybe_u32(params, p, true))
                trace_recover!(tr)
                # stopped: neither a bad prime nor another shape
                abort[] && return [nothing]
                return [failed]
            end
            return [(shape[], [copy(c) for c in tr.gb_basis.coeffs])]
        end
        all(p -> modular_accept_prime(state, p), ps) || return fill(nothing, composite)
        primes_x = ntuple(k -> Int32(ps[k]), composite)
        ring_zp_x, basis_zp_x = modular_reduce_mod_p_in_batch!(ring, basis_zz, primes_x)
        tr.buf_basis = basis_zp_x
        tr.ring = ring_zp_x
        if !f4_apply!(tr, param_mod_p(params, CN(primes_x), using_wide_type_for_coeffs=false))
            trace_recover!(tr)
            return fill(failed, composite)
        end
        [(shape[], c) for c in ir_unpack_composite_coefficients(tr.gb_basis.coeffs)]
    end

    # the replay recorded by the first copy of the trace to apply, the others waiting, then
    # shared (read only) by every copy that never failed
    function apply_shared!(tr, prm)
        tr.abort = abort
        (tr.replay !== nothing || tr.nfail > 0) && return f4_apply!(tr, prm)
        @lock capture_lock begin
            if shared[] === nothing
                ok = f4_apply!(tr, prm)
                ok && (shared[] = tr.replay)
                return ok
            end
            tr.replay = shared[]
        end
        f4_apply!(tr, prm)
    end

    function check(qq, p)
        trace, ring_ff, ht = learnt[]
        state.gb_coeffs_qq = qq
        valid = modular_lift_check!(
            state,
            ring_ff,
            basis,
            basis_zz,
            trace.gb_basis,
            ht,
            params,
            heuristic=false
        )
        valid && return true
        # A rank drop at the learn prime can make every apply reproduce the
        # same incomplete basis. Failed images tell lift to learn a new trace.
        if last_rejected[] == qq
            relearn[] = true
        else
            last_rejected[] = deepcopy(qq)
        end
        false
    end

    r = RationalReconstruction.lift(
        learn,
        apply,
        check;
        bits=31,
        # Any number of initial primes can divide an input coefficient.
        maxlearn=typemax(Int),
        block=composite,
        threads=tasks,
        turn=n -> max(round(Int, n * params.batch_scaling), 1),
        integers=_INTEGERS[],
        crt=_LIFT_CRT,
        log=(e, _) -> (e === :check || e === :fail) && (abort[] = e === :check)
    )
    r === nothing && throw("Cannot find a lucky prime. Groebner.jl gives up.")
    trace, _, ht = learnt[]
    gb_monoms, _ = basis_export_data(trace.gb_basis, ht)
    gb_monoms, r.qq
end

###
# Classic multi-modular strategy

function _groebner_classic_modular(
    ring::PolyRing,
    monoms::Vector{Vector{M}},
    coeffs::Vector{Vector{C}},
    params::AlgorithmParameters
) where {M <: Monom, C <: CoeffQQ}
    # Initialize supporting structs
    basis, pairset, hashtable =
        f4_initialize_structs(ring, monoms, coeffs, params, make_monic=false)
    basis_zz = clear_denominators!(basis, deepcopy=false)
    state = ModularState{BigInt, C, CoeffModular}(basis_zz.coeffs)
    prime = _groebner_guess_lucky_prime(state, ring, basis_zz, pairset, hashtable, params)

    ring_ff, basis_ff = modular_reduce_mod_p!(ring, basis_zz, prime, deepcopy=true)
    params_zp = param_mod_p(params, prime)
    f4!(ring_ff, basis_ff, pairset, hashtable, params_zp)
    # NOTE: basis_ff may not own its coefficients, one should not mutate it
    # directly further in the code

    # CRT and rational reconstruction settings
    push!(state.used_primes, prime)
    push!(state.gb_coeffs_ff_all, basis_ff.coeffs)
    modular_prepare!(state)

    # At this point, either the reconstruction or the correctness check failed.
    # Continue to compute Groebner bases modulo different primes in batches. 
    composite = 1
    tasks = 1
    batch_scaling = params.batch_scaling
    primes_used = 1
    correct_basis = false
    batch = 1

    while !correct_basis
        batch = get_next_batch(primes_used, batch, batch_scaling, composite, tasks)

        for j in 1:batch
            prime = modular_next_prime!(state)
            ring_ff, basis_ff = modular_reduce_mod_p!(ring, basis_zz, prime, deepcopy=true)
            params_zp = param_mod_p(params, prime)
            f4!(ring_ff, basis_ff, pairset, hashtable, params_zp)
            push!(state.used_primes, prime)
            push!(state.gb_coeffs_ff_all, basis_ff.coeffs)
            primes_used += 1
        end

        # Every coefficient is checked modulo the last prime: the heuristic check on
        # the sizes, which assumes a balanced reconstruction, is not needed
        modular_lift_basis!(state, params.tasks) || continue
        correct_basis = modular_lift_check!(
            state,
            ring_ff,
            basis,
            basis_zz,
            basis_ff,
            hashtable,
            params,
            heuristic=false
        )
        correct_basis || modular_lift_reset!(state)
    end

    gb_monoms, _ = basis_export_data(basis_ff, hashtable)
    gb_coeffs_qq = state.gb_coeffs_qq

    return gb_monoms, gb_coeffs_qq
end
