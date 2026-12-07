using Test, AbstractAlgebra, Groebner

@testset "packed replay rows" begin
    hi = typemax(Int32)
    run = [collect(Int32(100):Int32(500)); Int32(1):Int32(32)]
    rows = [Int32[], Int32[hi, 1, 65_536, 128], run]
    packed = Groebner._pack_replay_rows(rows)
    @test Groebner._unpack_replay_rows(packed) == rows
    for (i, row) in pairs(rows)
        @test Groebner._replay_support_matches(row, packed, i)
        @test !Groebner._replay_support_matches([row; Int32(1)], packed, i)
        isempty(row) && continue
        wrong = copy(row)
        wrong[end] -= 1
        @test !Groebner._replay_support_matches(wrong, packed, i)
        @test !Groebner._replay_support_matches(row[1:(end - 1)], packed, i)
    end
end

@testset "record and replay assembled F4 matrices" begin
    system(p) = Groebner.Examples.katsuran(4, k=AbstractAlgebra.GF(p))
    trace, _ = Groebner.groebner_learn(system(268435399))
    tr = only(values(trace.recorded_traces))
    @test isnothing(tr.replay)
    for p in (268435459, 268435463, 268435493)
        input = system(p)
        @test Groebner.groebner_apply!(trace, input) == (true, Groebner.groebner(input))
    end
    @test length(tr.replay.steps) == length(tr.matrix_infos) - 1 > 0
    @test !isnothing(tr.replay.final)
end

@testset "a trailing term vanishes at the apply prime" begin
    learn_prime, apply_prime = 268435399, 268435459
    function system(p)
        _, (x, y) = polynomial_ring(AbstractAlgebra.GF(p), ["x", "y"], internal_ordering=:degrevlex)
        [x + y + 1, x * y + (apply_prime + 1) * y]
    end
    input, changed = system(learn_prime), system(apply_prime)
    trace, learned = Groebner.groebner_learn(input)
    expected = Groebner.groebner(changed)

    # The first sparse apply must leave the trace usable for a full recording.
    @test Groebner.groebner_apply!(trace, changed) == (true, expected)
    @test Groebner.groebner_apply!(trace, input) == (true, learned)
    @test !isnothing(only(values(trace.recorded_traces)).replay)
    @test Groebner.groebner_apply!(trace, changed) == (true, expected)

    # The coefficient API retains the learned slot for y in the row y^2.
    ring = Groebner.PolyRing(2, Groebner.DegRevLex(), apply_prime)
    monoms = [[[1, 0], [0, 1], [0, 0]], [[1, 1], [0, 1]]]
    @test Groebner.groebner_apply!(trace, ring, monoms, [[1, 1, 1], [1, 1]]) ==
          (true, [[1, 1, 1], [1, 0]])
    @test Groebner.groebner_apply!(trace, input) == (true, learned)
end

@testset "recover from a changed final output support" begin
    _, (x, y, z, w) = polynomial_ring(
        AbstractAlgebra.GF(268435459),
        ["x", "y", "z", "w"],
        internal_ordering=:degrevlex
    )
    f = x^2 + x * y + x * z + x * w
    input = [f, y + z + 2w]
    changed = [f, y + 2z + w]
    trace, gb = Groebner.groebner_learn(input)
    # Reducing f leaves x^2 - x*w or x^2 - x*z, with the same number of terms.
    # Exercise the mismatch once while recording and again during replay.
    for _ in 1:2
        @test !first(Groebner.groebner_apply!(trace, changed))
        @test Groebner.groebner_apply!(trace, input) == (true, gb)
    end
    @test Groebner.groebner_apply!(trace, input) == (true, gb)
end

@testset "auxiliary pivot changes are handled consistently during replay" begin
    _, (t, x, y, z, w) = polynomial_ring(
        AbstractAlgebra.GF(268435459),
        ["t", "x", "y", "z", "w"],
        internal_ordering=:degrevlex
    )
    first_row = x^2 + x * y
    last_row = t^3 + x * y^2 + 5x * y * z + 7x * y * w
    input = [first_row, y^2 + x * z + y * z + x * w + 2y * w, last_row]
    changed = [first_row, y^2 + x * z + 2y * z + x * w + y * w, last_row]
    trace, gb = Groebner.groebner_learn(input)
    # The auxiliary row x * input[2] ends in x*y*w. Under specialization it ends
    # in x*y*z. Both have the same term count and every returned support agrees.
    support(f) = collect(AbstractAlgebra.exponent_vectors(f))
    changed_gb = Groebner.groebner(changed)
    @test support.(gb) == support.(changed_gb)

    recording_ok, recorded = Groebner.groebner_apply!(trace, changed)
    recording_ok && @test recorded == changed_gb
    @test Groebner.groebner_apply!(trace, input) == (true, gb)
    replay_ok, replayed = Groebner.groebner_apply!(trace, changed)
    @test replay_ok == recording_ok
    replay_ok && @test replayed == changed_gb
    @test Groebner.groebner_apply!(trace, input) == (true, gb)
end
