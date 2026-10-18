# BHNumberConservingLiouvillianPoint.jl
#
# ONE parameter point of the dense Liouvillian calculation, in a single process on a single BLAS
# thread - plus everything about a point that BHNumberConservingLiouvillianMap.jl, which runs whole
# tasks of points on many workers, shares with it: the point itself, the dimensions of its blocks
# and the memory they need, the computation (spectra of the Z_L blocks, gap, statistics) and the
# table line and spectrum files it writes.  The Map driver includes this file on every worker, so a
# point computed here and one computed by a task are written in exactly the same format.
#
# USAGE (from the repository root)
#
#   julia BHNumberConservingLiouvillianPoint.jl --N 16 --g -30 --eta 4 [--kappa 0.3] [--Gsym 0]
#                                               [--sectors 0,1] [--threads 1]
#
# --N --g --eta  the point (required); --kappa defaults to 0.3, --Gsym (the symmetric background
#                hopping rate, unscaled - see LiouvillianParameters) to 0
# --sectors      the Z_L blocks to diagonalise: 0,1 (default; q = 0 holds the steady state and
#                gives the gap) or 1 (the clean block q = 2π/3 alone, half the time)
# --threads      BLAS threads (default 8).  On the laptop 8 threads make one point about 2.2x faster
#                and more than 8 are slower again; change to 1 when several points run side by side.
#
# The reflection parity is resolved automatically at η = 0, the only case in which it is a
# symmetry.  A point already in the table with the requested blocks is not computed again (delete
# its line to redo it); one stored without a requested block is computed again and its line replaced.
#
# OUTPUT in $BH_RESULTS_DIR (default ~/results/bh/number-conserving/quantum/3): one line appended to
# points.txt and the spectra in spectra/points/, in the format documented in the header of
# BHNumberConservingLiouvillianMap.jl, so `BHNumberConservingLiouvillianAnalysis.jl moving` finds
# them like any other.  Each run appends a single line, so several can run side by side.

ENV["CD_NO_PLOTS"] = "true"
isdefined(Main, :LiouvillianSector) || include(joinpath(@__DIR__, "BHNumberConservingLiouvillian.jl"))

using LinearAlgebra
using Printf
using Dates

const RESULTS = get(ENV, "BH_RESULTS_DIR",
    joinpath(homedir(), "results", "bh", "number-conserving", "quantum", "3"))

const SECTOR_LABELS = ("m1", "m0", "m0p", "m0m")
const WINDOWS = ("bulk", "w8", "w12", "w16")
const STATISTICS = ("n", "var", "small", "r", "cos")
const WINDOW_CUTS = Dict("bulk" => nothing, "w8" => -8.0, "w12" => -12.0, "w16" => -16.0)

ColumnNames() = vcat(["N", "g", "eta", "kappa", "Gsym", "seconds", "zeros", "gap", "lead_re", "lead_im"],
                     [s * "_" * c for s in SECTOR_LABELS for c in vcat(["dim", "real"],
                         [w * "_" * x for w in WINDOWS for x in STATISTICS])])


# ---------------------------------------------------------------------------------------------
# The point, its blocks and their memory
# ---------------------------------------------------------------------------------------------

""" One unit of work: a parameter point at one N, which sectors to diagonalise (`only = nothing`
    means all, i.e. q = 0 and q = 2 pi / 3, the third being the conjugate of the second), whether
    to resolve the reflection parity, and whether to save the eigenvalues. """
Point(N, g, η; κ = 0.3, Γsym = 0.0, only = nothing, parity = false, save = true) =
    (N = N, g = float(g), η = float(η), κ = float(κ), Γsym = float(Γsym), only = only,
     parity = parity, save = save)

PointKey(N, g, η, κ, Γsym) = @sprintf("%d_%.4f_%.4f_%.4f_%.6f", N, g, η, κ, Γsym)
PointKey(point) = PointKey(point.N, point.g, point.η, point.κ, point.Γsym)

""" Memory a point holds while it runs, in GB: dense copies of its largest sector (block, LAPACK
    workspace and Hessenberg copy; the parity split adds the reflection matrix and its
    eigenvectors) plus the Julia process itself. """
function PointMemory(point)
    n = binomial(point.N + 2, 2)^2 / 3
    copies = point.parity && point.η == 0 ? 5 : 3
    return copies * 16 * n^2 / 1e9 + 0.4
end

const SECTOR_SIZES = Dict{Int, Vector{Int}}()

""" The Liouvillian blocks a point diagonalises, with their exact dimensions (SectorDimensions
    counts them from the translation orbits, nothing is built).  q = 4π/3 is never diagonalised -
    it is the complex conjugate of q = 2π/3 - and at η = 0 with `parity` the q = 0 block is split
    into its two reflection parities, of about half the size each. """
function PointSectors(point)
    sizes = get!(() -> SectorDimensions(3, point.N).sectors, SECTOR_SIZES, point.N)
    return [(m = m, dimension = sizes[m + 1], split = point.parity && point.η == 0 && m == 0)
            for m in (isnothing(point.only) ? (0, 1) : point.only)]
end

SectorText(point) = join([@sprintf("q = %s: %d x %d%s", ("0", "2π/3", "4π/3")[s.m + 1], s.dimension,
                                   s.dimension, s.split ? " (2 parity blocks)" : "")
                          for s in PointSectors(point)], ", ")

""" One dense copy of the largest block of a point, in GB. """
CopyMemory(point) = 16 * maximum(s.dimension for s in PointSectors(point))^2 / 1e9


# ---------------------------------------------------------------------------------------------
# Computation: one point -> one table line (and its spectra)
# ---------------------------------------------------------------------------------------------

""" (n, var(s), P(s < 1/2), <|z|>, -<cos>) of one sector in one window, NaN when the window
    holds too few eigenvalues for the local unfolding (4 x neighbours). """
function WindowRow(values, window; neighbours = 30, keep = 0.5)
    cut = WINDOW_CUTS[window]
    decaying = count(z -> abs(z) > 1e-8 && (isnothing(cut) || real(z) >= cut), values)
    (decaying <= 4 * neighbours || length(values) <= 4 * neighbours + 1) && return fill(NaN, 5)

    spacings = NearestNeighbourSpacings(values; neighbours = neighbours, keep = keep, window = cut)
    ratios = ComplexSpacingRatios(values; neighbours = neighbours, keep = keep, window = cut)
    summary = StatisticsSummary(spacings, ratios)
    return [summary.count, summary.varianceSpacing, summary.smallSpacings,
            summary.meanRadius, summary.minusCosine]
end

SectorLabel(s) = s.parity == 1 ? "m0p" : s.parity == -1 ? "m0m" : "m$(s.m)"

SpectrumFile(directory, point, label) = joinpath(directory,
    @sprintf("L3_N%02d_g%.4f_e%.4f_k%.4f_s%.6f_%s.txt", point.N, point.g, point.η, point.κ,
             point.Γsym, label))

""" Everything about one point, as the list of values of one table line.  With `verbose` every
    block reports when it is done - from N = 14 on a block takes minutes (in the Map driver the
    line is prefixed with the worker, whose point the master's start line names). """
function ComputePoint(point, spectraDirectory, labels, windows; verbose = point.N >= 14)
    p = LiouvillianParameters(3, point.N; g = point.g, η = point.η, κ = point.κ,
                              Γsym = point.Γsym)
    seconds = @elapsed sectors = SectorSpectra(p; verbose = verbose, only = point.only,
                                               parity = point.parity)

    # q = 4 pi / 3 is the complex conjugate of q = 2 pi / 3 - a duplicate, not a new sample
    sectors = [s for s in sectors if s.m <= p.L - s.m || s.m == 0]

    hasZero = any(s.m == 0 for s in sectors)
    zeroCount = hasZero ? sum(count(z -> abs(z) < 1e-8, s.values) for s in sectors if s.m == 0) : -1
    decaying = vcat([filter(z -> abs(z) > 1e-8, s.values) for s in sectors]...)
    lead = decaying[argmax(real.(decaying))]
    gap = hasZero ? -real(lead) : NaN

    columns = Dict{String, Vector{Float64}}()
    for s in sectors
        label = SectorLabel(s)
        real_ = count(z -> abs(imag(z)) < 1e-9 * max(1.0, abs(z)), s.values) / length(s.values)
        columns[label] = vcat([length(s.values), real_],
                              vcat([WindowRow(s.values, w) for w in windows]...))

        if point.save
            open(SpectrumFile(spectraDirectory, point, label), "w") do io
                for z in s.values
                    @printf(io, "%.15e\t%.15e\n", real(z), imag(z))
                end
            end
        end
    end

    width = 2 + 5 * length(windows)
    row = [point.N, point.g, point.η, point.κ, point.Γsym, seconds, zeroCount, gap,
           real(lead), imag(lead)]
    for label in labels
        append!(row, get(columns, label, fill(NaN, width)))
    end
    return row
end


# ---------------------------------------------------------------------------------------------
# Table and output helpers
# ---------------------------------------------------------------------------------------------

""" The PointKey of a table line (nothing for the header and for broken lines). """
function LineKey(line)
    startswith(line, "#") && return nothing
    fields = split(line, '\t')
    length(fields) < 5 && return nothing
    return PointKey(round(Int, parse(Float64, fields[1])), parse.(Float64, fields[2:5])...)
end

function ReadDone(table)
    isfile(table) || return Set{String}()
    return Set(key for key in (LineKey(line) for line in eachline(table)) if !isnothing(key))
end

FormatValue(x) = isnan(x) ? "NaN" : isinteger(x) && abs(x) < 1e9 ? string(Int(x)) : @sprintf("%.10g", x)

function AppendRow(table, row)
    isfile(table) || open(io -> println(io, "# ", join(ColumnNames(), "\t")), table, "w")
    open(io -> println(io, join(FormatValue.(row), "\t")), table, "a")
end

Stamp(t = now()) = Dates.format(t, "yyyy-mm-dd HH:MM:SS")

Duration(seconds) = seconds < 120 ? @sprintf("%.1f s", seconds) :
                    seconds < 7200 ? @sprintf("%.1f min", seconds / 60) : @sprintf("%.2f h", seconds / 3600)


# ---------------------------------------------------------------------------------------------
# A single point from the command line
# ---------------------------------------------------------------------------------------------

const USAGE = "usage: julia BHNumberConservingLiouvillianPoint.jl --N 16 --g -30 --eta 4 [--kappa 0.3] [--Gsym 0] [--sectors 0,1] [--threads 8]"

const BLOCK_NAMES = Dict("m1" => "q = 2π/3", "m0" => "q = 0", "m0p" => "q = 0, P = +1", "m0m" => "q = 0, P = -1")

""" The table labels of the blocks a point computes (with the parity split, m0p stands for both). """
BlockLabels(point) = [s.m == 1 ? "m1" : s.split ? "m0p" : "m0" for s in PointSectors(point)]

""" The table line of a point, as numbers, or nothing. """
function ExistingRow(table, point)
    isfile(table) || return nothing
    for line in eachline(table)
        LineKey(line) == PointKey(point) && return parse.(Float64, split(line, '\t'))
    end
    return nothing
end

""" Rewrites the table without the lines of one point - when it is computed again with more blocks. """
function RemoveRows(table, key)
    kept = [line for line in readlines(table) if LineKey(line) != key]
    open(io -> foreach(line -> println(io, line), kept), table, "w")
end

function Options(arguments)
    options = Dict("kappa" => "0.3", "Gsym" => "0", "sectors" => "0,1", "threads" => "8")
    isodd(length(arguments)) && (println(USAGE); exit(1))
    for i = 1:2:length(arguments)
        startswith(arguments[i], "--") || (println("unexpected argument ", arguments[i]); println(USAGE); exit(1))
        options[arguments[i][3:end]] = arguments[i + 1]
    end
    all(haskey(options, name) for name in ("N", "g", "eta")) || (println(USAGE); exit(1))
    return options
end

function PrintHeader(point, threads, table, spectraDirectory)
    d = binomial(point.N + 2, 2)
    memory = PointMemory(point)
    ram = Sys.total_memory() / 1e9
    blocks = PointSectors(point)

    println("=" ^ 100)
    @printf("BHNumberConservingLiouvillianPoint.jl - started %s on %s\n", Stamp(), gethostname())
    @printf("  Julia %s, %d BLAS thread%s (%s), %.1f GB RAM\n", VERSION, threads, threads == 1 ? "" : "s",
            basename(BLAS.get_config().loaded_libs[1].libname), ram)
    @printf("  point     N = %d, g = %g, η = %g, κ = %g, Γsym = %g;  reflection parity %s\n",
            point.N, point.g, point.η, point.κ, point.Γsym,
            point.parity ? "resolved (η = 0)" : "not a symmetry (η ≠ 0)")
    @printf("  sizes     d_N = C(N + 2, 2) = %d;  (N, N) block d_N^2 = %d, split by Z_3 into blocks of ~d_N^2 / 3\n", d, d^2)
    @printf("  blocks    %s%s\n", SectorText(point),
            any(s.m == 1 for s in blocks) ? "  (q = 4π/3 by conjugation of q = 2π/3)" : "")
    @printf("  memory    one dense copy %.2f GB, ~%.1f GB while running%s\n", CopyMemory(point), memory,
            memory > ram ? @sprintf(" - MORE than the %.1f GB of RAM here, it will swap or fail", ram) : "")
    # 13.7 s for the 2760 x 2760 block (N = 12) on the laptop, one thread, nothing else running
    @printf("  expected  roughly %s per block on the laptop with 1 thread (∝ dimension^3, fair from N = 14 on; about half with 8 threads)\n",
            Duration(13.7 * (maximum(s.dimension for s in blocks) / 2760)^3))
    @printf("  table     %s\n  spectra   %s\n", table, spectraDirectory)
    println("=" ^ 100)
    flush(stdout)
end

function PrintResult(point, row, seconds, table, spectraDirectory)
    names = ColumnNames()
    Value(name) = row[findfirst(==(name), names)]
    Number(x, format) = isnan(x) ? "-" : Printf.format(Printf.Format(format), x)

    println("=" ^ 100)
    @printf("%s  done in %s (diagonalisation %s)\n", Stamp(), Duration(seconds), Duration(Value("seconds")))
    if Value("zeros") >= 0
        @printf("  steady states %d, gap %.6f, slowest decaying mode %.6f %+.6fi\n", Value("zeros"),
                Value("gap"), Value("lead_re"), Value("lead_im"))
    else
        @printf("  slowest decaying mode of the clean block %.6f %+.6fi (the gap needs q = 0: --sectors 0,1)\n",
                Value("lead_re"), Value("lead_im"))
    end

    println("\n  block             dim   real   window       n    <|z|>   -<cos>   var(s)  P(s<1/2)")
    for label in SECTOR_LABELS
        isnan(Value(label * "_dim")) && continue
        for (i, window) in enumerate(WINDOWS)
            column(x) = Value("$(label)_$(window)_$(x)")
            @printf("  %-14s %6s  %5s   %-6s  %6s   %6s   %6s   %6s   %6s\n",
                    i == 1 ? BLOCK_NAMES[label] : "", i == 1 ? string(Int(Value(label * "_dim"))) : "",
                    i == 1 ? @sprintf("%.3f", Value(label * "_real")) : "",
                    window == "bulk" ? "bulk" : "Re ≥ -" * window[2:end], Number(column("n"), "%.0f"),
                    Number(column("r"), "%.4f"), Number(column("cos"), "%.4f"),
                    Number(column("var"), "%.4f"), Number(column("small"), "%.3f"))
        end
    end
    @printf("  Ginibre (A): <|z|> %.4f, -<cos> %.4f, var(s) %.4f;  2D Poisson: %.4f, %.4f, %.4f;  AI-dagger (q = 0): 0.722, 0.193\n",
            REFERENCE.ginibreRadius, REFERENCE.ginibreCosine, REFERENCE.ginibreVariance,
            REFERENCE.poissonRadius, REFERENCE.poissonCosine, REFERENCE.poissonVariance)
    println("  'real' is the fraction of exactly real eigenvalues; bulk is the densest half of the block")

    println("\n  table    ", table)
    println("  spectra")
    for label in SECTOR_LABELS
        isnan(Value(label * "_dim")) || println("    ", SpectrumFile(spectraDirectory, point, label))
    end
    println("=" ^ 100)
end

function RunPoint(arguments)
    options = Options(arguments)
    threads = parse(Int, options["threads"])
    BLAS.set_num_threads(threads)

    sectors = sort(unique(parse.(Int, split(options["sectors"], ','))))
    issubset(sectors, (0, 1)) || (println("--sectors takes 0 and/or 1 (q = 4π/3 is the conjugate of q = 2π/3)"); exit(1))
    η = parse(Float64, options["eta"])
    point = Point(parse(Int, options["N"]), parse(Float64, options["g"]), η;
                  κ = parse(Float64, options["kappa"]), Γsym = parse(Float64, options["Gsym"]),
                  only = sectors == [0, 1] ? nothing : sectors, parity = η == 0)

    table = joinpath(RESULTS, "points.txt")
    spectraDirectory = joinpath(RESULTS, "spectra", "points")
    mkpath(spectraDirectory)

    PrintHeader(point, threads, table, spectraDirectory)
    existing = ExistingRow(table, point)
    if !isnothing(existing)
        names = ColumnNames()
        absent = [label for label in BlockLabels(point) if isnan(existing[findfirst(==(label * "_dim"), names)])]
        if isempty(absent)
            println("this point is already in the table - nothing to compute (delete its line to compute it again)")
            return
        end
        println("the table has this point without ", join([BLOCK_NAMES[label] for label in absent], ", "),
                " - computing it again; the new line will replace the old one")
    end

    @printf("%s  diagonalising %d block%s\n", Stamp(), length(PointSectors(point)),
            length(PointSectors(point)) == 1 ? "" : "s")
    flush(stdout)
    start = time()
    row = ComputePoint(point, spectraDirectory, SECTOR_LABELS, WINDOWS; verbose = true)
    isnothing(existing) || RemoveRows(table, PointKey(point))
    AppendRow(table, row)
    PrintResult(point, row, time() - start, table, spectraDirectory)
end

if abspath(PROGRAM_FILE) == @__FILE__
    RunPoint(ARGS)
end
