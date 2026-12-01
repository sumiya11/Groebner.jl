# This file is a part of Groebner.jl. License is GNU GPL v2.

# Column indices must stay in coefficient order. In particular, a row can cross
# the partition between pivot and non-pivot columns in either direction.
struct PackedReplayRows
    offsets::Vector{Int}   # negative for rows stored as consecutive runs
    lengths::Vector{Int32}
    columns::Vector{UInt8}
end

Base.length(rows::PackedReplayRows) = length(rows.lengths)

@inline _replay_zigzag(d::Int64) = UInt32(xor(d << 1, d >> 63))
@inline _replay_unzigzag(u::UInt32) = xor(Int64(u >> 1), -Int64(u & 0x01))

@inline function _replay_varint_size(u::UInt32)
    u < 0x80 && return 1
    u < 0x4000 && return 2
    u < 0x200000 && return 3
    u < 0x10000000 && return 4
    5
end

@inline function _replay_write_varint!(bytes, pos, u::UInt32)
    @inbounds while u >= 0x80
        bytes[pos] = (u % UInt8) | 0x80
        u >>= 7
        pos += 1
    end
    @inbounds bytes[pos] = UInt8(u)
    pos + 1
end

@inline function _replay_read_varint(bytes, pos)
    @inbounds byte = bytes[pos]
    pos += 1
    u = UInt32(byte & 0x7f)
    shift = 7
    @inbounds while byte >= 0x80
        byte = bytes[pos]
        pos += 1
        u |= UInt32(byte & 0x7f) << shift
        shift += 7
    end
    u, pos
end

# Choose the smaller encoding per row: signed column gaps, or pairs of a
# signed gap and the length of the consecutive run starting there.
function _pack_replay_rows(rows)
    offsets = Vector{Int}(undef, length(rows))
    lengths = Vector{Int32}(undef, length(rows))
    next = 1
    @inbounds for i in eachindex(rows)
        row = rows[i]
        lengths[i] = length(row)
        literal_bytes = run_bytes = run = 0
        previous = Int64(0)
        for column in row
            gap = Int64(column) - previous
            bytes = _replay_varint_size(_replay_zigzag(gap))
            literal_bytes += bytes
            if run == 0 || gap != 1
                run > 0 && (run_bytes += _replay_varint_size(UInt32(run)))
                run_bytes += bytes
                run = 0
            end
            run += 1
            previous = Int64(column)
        end
        run > 0 && (run_bytes += _replay_varint_size(UInt32(run)))
        offsets[i] = run_bytes < literal_bytes ? -next : next
        next += min(run_bytes, literal_bytes)
    end
    columns = Vector{UInt8}(undef, next - 1)
    @inbounds for i in eachindex(rows)
        row = rows[i]
        pos = abs(offsets[i])
        previous = Int64(0)
        if offsets[i] > 0
            for column in row
                gap = _replay_zigzag(Int64(column) - previous)
                pos = _replay_write_varint!(columns, pos, gap)
                previous = Int64(column)
            end
        else
            j = 1
            while j <= length(row)
                start = Int64(row[j])
                stop = j + 1
                while stop <= length(row) && Int64(row[stop]) == Int64(row[stop - 1]) + 1
                    stop += 1
                end
                pos = _replay_write_varint!(columns, pos, _replay_zigzag(start - previous))
                pos = _replay_write_varint!(columns, pos, UInt32(stop - j))
                previous = Int64(row[stop - 1])
                j = stop
            end
        end
    end
    PackedReplayRows(offsets, lengths, columns)
end

# Visit decoded columns in order, stopping as soon as the callback returns false.
function _replay_decode_row(visit::F, rows::PackedReplayRows, i) where {F}
    pos = abs(rows.offsets[i])
    n = Int(rows.lengths[i])
    previous = Int64(0)
    if rows.offsets[i] > 0
        @inbounds for j in 1:n
            gap, pos = _replay_read_varint(rows.columns, pos)
            previous += _replay_unzigzag(gap)
            visit(j, previous) || return false
        end
    else
        j = 1
        @inbounds while j <= n
            gap, pos = _replay_read_varint(rows.columns, pos)
            count, pos = _replay_read_varint(rows.columns, pos)
            start = previous + _replay_unzigzag(gap)
            for k in 0:(Int(count) - 1)
                visit(j + k, start + k) || return false
            end
            j += Int(count)
            previous = start + Int(count) - 1
        end
    end
    true
end

function _unpack_replay_rows(rows::PackedReplayRows)
    result = Vector{Vector{ColumnLabel}}(undef, length(rows))
    @inbounds for i in eachindex(result)
        row = Vector{ColumnLabel}(undef, rows.lengths[i])
        _replay_decode_row(rows, i) do j, column
            @inbounds row[j] = column
            true
        end
        result[i] = row
    end
    result
end

function _replay_support_matches(row, rows::PackedReplayRows, i)
    length(row) == rows.lengths[i] || return false
    _replay_decode_row(rows, i) do j, column
        @inbounds row[j] == column
    end
end

struct ReplayMatrix
    upper_rows::PackedReplayRows
    lower_rows::PackedReplayRows
    ncols_left::Int
    ncols_right::Int
end

struct ReplayStep
    input::ReplayMatrix
    output::PackedReplayRows
end

struct FinalReplayMatrix{M, Ord}
    input::ReplayMatrix
    column_to_monom::Vector{MonomId}
    symbol_ht::MonomialHashtable{M, Ord}
end

mutable struct ReplayCache{M, Ord}
    steps::Vector{ReplayStep}
    final::Union{Nothing, FinalReplayMatrix{M, Ord}}
end

ReplayCache(::MonomialHashtable{M, Ord}) where {M, Ord} = ReplayCache{M, Ord}(ReplayStep[], nothing)

function _replay_capture_start(matrix)
    ReplayMatrix(
        _pack_replay_rows(@view(matrix.upper_rows[1:(matrix.nrows_filled_upper)])),
        _pack_replay_rows(@view(matrix.lower_rows[1:(matrix.nrows_filled_lower)])),
        matrix.ncols_left,
        matrix.ncols_right
    )
end

function _replay_capture_end!(cache, input, matrix)
    output = _pack_replay_rows(@view(matrix.lower_rows[1:(matrix.npivots)]))
    push!(cache.steps, ReplayStep(input, output))
    nothing
end

function _replay_restore!(input, trace, iteration, matrix)
    matrix.upper_rows = _unpack_replay_rows(input.upper_rows)
    matrix.lower_rows = _unpack_replay_rows(input.lower_rows)
    # Linear algebra permutes or overwrites both coefficient maps.
    matrix.upper_to_coeffs = copy(first(trace.matrix_upper_rows[iteration]))
    matrix.lower_to_coeffs = copy(first(trace.matrix_lower_rows[iteration]))
    matrix.nrows_filled_upper = length(input.upper_rows)
    matrix.nrows_filled_lower = length(input.lower_rows)
    matrix.ncols_left = input.ncols_left
    matrix.ncols_right = input.ncols_right
    nothing
end

function _replay_iteration!(step::ReplayStep, trace, iteration, basis, matrix, params)
    _replay_restore!(step.input, trace, iteration, matrix)
    flag = linalg_main!(matrix, basis, params, trace, linalg=LinearAlgebra(:apply, :sparse))
    flag || return false
    matrix.npivots == length(step.output) || return false
    basis_resize_if_needed!(basis, matrix.npivots)
    @inbounds for i in 1:(matrix.npivots)
        row = matrix.lower_rows[i]
        _replay_support_matches(row, step.output, i) || return false
        basis.coeffs[basis.n_processed + i] = matrix.some_coeffs[matrix.lower_to_coeffs[row[1]]]
    end
    basis.n_filled += matrix.npivots
    true
end

function _replay_capture_final!(cache, matrix, symbol_ht)
    # Final autoreduction reads the column map and the final symbolic table
    # when converting its pivots back to basis elements.
    cache.final =
        FinalReplayMatrix(_replay_capture_start(matrix), matrix.column_to_monom, symbol_ht)
    nothing
end

function _replay_restore_final!(cache, trace, matrix)
    final = cache.final
    _replay_restore!(final.input, trace, length(trace.matrix_upper_rows), matrix)
    matrix.column_to_monom = final.column_to_monom
    final.symbol_ht
end
