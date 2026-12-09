# run simulations with cs files. select which set

using Revise
using Radiant
using JLD2
using PyPlot
pygui(false)

# ===================== PARAMETERS =====================

const SELECTED_SETS = ["Copper"] # chose from "SETS"

# (thickness in cm, beam energy in MeV)
const CASES = [
    (0.05,0.5),
    (0.05,0.25)
]

const SETS = Dict(
    "noPhotoelectric" => (
        material = ("gold", ["Au"]),
        ref = "noRIA_noPhotoelectric",
        files = [
            #("noRIA",                 joinpath(@__DIR__, "cs_noRIA_Au_0to1MeV_10KeVbinWidth_2026-07-21_23_14_06_341.jld2"), "blue",   "-"),
            ("noRIA_noPhotoelectric", joinpath(@__DIR__, "cs_Au_noRIA_1MeV_bw0p01004MeV_20261208_143158_noPhotoelectric.jld2"), "blue", "-"),
            ("RIA_noPhotoelectric",   joinpath(@__DIR__, "cs_Au_RIA_1MeV_bw0p01004MeV_20261209_145026_noPhotoelectric.jld2"),   "orange",  "-"),
        ],

    ),
    "comptonOnly" => (
        material = ("gold", ["Au"]),
        ref = "noRIA_compton",
        files = [
            ("noRIA_compton", joinpath(@__DIR__, "cs_Au_noRIA_0p5MeV_bw0p005015MeV_20261208_144514_onlyCompton.jld2"), "blue",   "-"),
            ("RIA_compton",   joinpath(@__DIR__, "cs_Au_RIA_0p5MeV_bw0p005015MeV_20261208_161232_onlyCompton.jld2"),   "orange", "-"),
        ],
    ),

        "Copper" => (
        material = ("copper", ["Cu"]),
        ref = "noRIA_Copper",
        files = [
            ("noRIA_Copper", joinpath(@__DIR__, "cs_Cu_noRIA_0p3MeV_bw0p005034MeV_20261209_152353.jld2"), "blue",   "-"),
            ("RIA_Copper",   joinpath(@__DIR__, "cs_Cu_RIA_0p3MeV_bw0p005034MeV_20261209_154418.jld2"),   "orange", "-"),
        ],
    ),
)

const NVOX = 100
const VOX  = [1, cld(NVOX, 2), NVOX]        # front, middle, back
const PLOT_ELECTRONS = false
const REL_FLOOR = 1e-6                      # ignore bins where the reference is < REL_FLOOR * max

const OUTDIR      = joinpath(@__DIR__, "radiant_comparison")
const RESULTS_DIR = joinpath(OUTDIR, "results")

# ===================== RADIANT =====================

load_cs(file) = JLD2.load(file)["xs_full"]

function make_solver(particle, kind)
    s = Discrete_Ordinates()
    s.set_particle(particle)
    s.set_solver_type(kind)
    s.set_acceleration("livolant")
    s.set_quadrature("gauss-lobatto", 8)
    s.set_angular_boltzmann("galerkin")
    kind == "BFP" && s.set_angular_fokker_planck("finite-difference")
    s.set_convergence_criterion(1e-7)
    s.set_maximum_iteration(300)
    s.set_scheme("E", "DG", 2)
    s.set_scheme("x", "DG", 2)
    kind == "BFP" && s.set_is_full_coupling(false)
    return s
end

function run_radiant(cs, material, thickness, E_beam)
    electron = Electron()
    positron = Positron()
    photon = Photon()
    cs.set_particles([electron, photon, positron])

    mat_name, elements = material
    mat = Material(mat_name)
    for el in elements
        mat.add_element(el)
    end

    geo = Geometry()
    geo.set_type("Cartesian")
    geo.set_dimension(1)
    geo.set_material_per_region([mat])
    geo.set_boundary_conditions("X-", "void")
    geo.set_boundary_conditions("X+", "void")
    geo.set_number_of_regions("X", 1)
    geo.set_voxels_per_region("X", [NVOX])
    geo.set_region_boundaries("X", [0.0, thickness])
    geo.build(cs)

    solvers = Solvers()
    solvers.add_solver(make_solver(electron, "BFP"))
    solvers.add_solver(make_solver(positron, "BFP"))
    solvers.add_solver(make_solver(photon, "BTE"))
    solvers.set_maximum_number_of_generations(20)
    solvers.set_convergence_criterion(1e-7)

    source = Surface_Source()
    source.set_particle(photon)
    source.set_intensity(1.0)
    group = argmin(abs.(cs.get_energies(photon) .- E_beam))
    source.set_energy_group(group)
    source.set_direction([1.0, 0.0, 0.0])
    source.set_location("X-")

    fixed_sources = Fixed_Sources(cs, geo, solvers)
    fixed_sources.add_source(source)

    computation = Computation_Unit()
    computation.set_cross_sections(cs)
    computation.set_geometry(geo)
    computation.set_solvers(solvers)
    computation.set_sources(fixed_sources)
    @time computation.run()

    return Dict(
        "energies"          => Float64.(computation.get_energies(photon)),
        "electron_energies" => Float64.(computation.get_energies(electron)),
        "photon_flux"       => Float64.(computation.get_flux(photon)[:, VOX]),
        "electron_flux"     => Float64.(computation.get_flux(electron)[:, VOX]),
        "group"             => group,
    )
end

# Cache key = cs file name + case, so a renamed/rebuilt cs file never reuses old results
function get_radiant(cs_cache, name, file, material, case_tag, thickness, E_beam)
    mkpath(RESULTS_DIR)
    stem = splitext(basename(file))[1]
    path = joinpath(RESULTS_DIR, "$(stem)__$(material[1])__$(case_tag).jld2")
    if isfile(path)
        println("  [$name] $case_tag: loaded cached result")
        return JLD2.load(path)["res"]
    end
    cs = get!(() -> load_cs(file), cs_cache, file)
    res = run_radiant(cs, material, thickness, E_beam)
    println("  [$name] $case_tag: ran Radiant (group $(res["group"]), midpoint $(res["energies"][res["group"]]) MeV)")
    JLD2.save(path, "res", res)
    return res
end

# ===================== PLOT =====================

# 100*(a-b)/b, NaN where the reference is negligible
function reldiff(a, b)
    r = 100 .* (a .- b) ./ b
    r[.!isfinite.(r) .| (b .<= REL_FLOOR * maximum(b))] .= NaN
    return r
end

function draw_flux!(ax, set, rad, E_beam, lab, fluxkey, energykey, i, title; fontsize=9, legend=false)
    for (name, _, color, ls) in set.files
        ax.semilogy(rad[name][energykey], rad[name][fluxkey][:, i], color=color, linestyle=ls, label=name)
    end
    ax.set_xlim(0, 1.05 * E_beam)
    ax.set_xlabel("Energy (MeV)")
    ax.set_ylabel("$lab / incident fluence")
    ax.set_title(title, fontsize=fontsize)
    legend && ax.legend(fontsize=8)
end

function draw_rel!(ax, set, rad, E_beam, fluxkey, energykey, i; legend=false)
    ref = set.ref
    for (name, _, color, ls) in set.files
        name == ref && continue
        r = reldiff(rad[name][fluxkey][:, i], rad[ref][fluxkey][:, i])
        ax.plot(rad[name][energykey], r, color=color, linestyle=ls, label="($name − $ref)/$ref")
    end
    ax.axhline(0, color="gray", linewidth=0.6)
    ax.set_xlim(0, 1.05 * E_beam)
    ax.set_xlabel("Energy (MeV)")
    ax.set_ylabel("Relative difference (%)")
    legend && ax.legend(fontsize=7)
end

function plot_case(set_name, set, case_tag, E_beam, rad)
    outdir = joinpath(OUTDIR, set_name)
    mkpath(outdir)
    quantities = [("Photon flux", "photon_flux", "energies", "photon")]
    PLOT_ELECTRONS && push!(quantities, ("Electron flux", "electron_flux", "electron_energies", "electron"))
    titles = ["Voxel 1 (front)", "Voxel $(VOX[2]) (middle)", "Voxel $(VOX[3]) (back)"]
    has_ref = set.ref !== nothing && length(set.files) > 1

    # all 3 voxels: one flux row (+ one relative-difference row) per quantity
    nrows = length(quantities) * (has_ref ? 2 : 1)
    fig, axs = subplots(nrows, 3, figsize=(15, 3.6 * nrows + 1), squeeze=false)
    row = 0
    for (lab, fluxkey, energykey, _) in quantities
        row += 1
        for i in 1:3
            draw_flux!(axs[row, i], set, rad, E_beam, lab, fluxkey, energykey, i,
                       "$lab, $(titles[i])"; legend=(row == 1 && i == 1))
        end
        if has_ref
            row += 1
            for i in 1:3
                draw_rel!(axs[row, i], set, rad, E_beam, fluxkey, energykey, i; legend=(i == 1))
            end
        end
    end
    fig.suptitle("$(titlecase(set.material[1])) $case_tag ($set_name)")
    tight_layout()
    savefig(joinpath(outdir, "spectra_$(case_tag).png"), dpi=130)
    close(fig)

    # middle voxel only
    for (lab, fluxkey, energykey, tag) in quantities
        fig, axs = subplots(has_ref ? 2 : 1, 1, figsize=(9, has_ref ? 9 : 6), squeeze=false)
        draw_flux!(axs[1, 1], set, rad, E_beam, lab, fluxkey, energykey, 2,
                   "$(titlecase(set.material[1])) $case_tag: $lab, $(titles[2])"; fontsize=12, legend=true)
        has_ref && draw_rel!(axs[2, 1], set, rad, E_beam, fluxkey, energykey, 2; legend=true)
        tight_layout()
        savefig(joinpath(outdir, "spectra_$(case_tag)_middle_$(tag).png"), dpi=150)
        close(fig)
    end
end

# ===================== MAIN =====================

function main()
    mkpath(OUTDIR)
    cs_cache = Dict{String,Any}()

    for set_name in SELECTED_SETS
        haskey(SETS, set_name) || error("Unknown set \"$set_name\". Available: $(join(keys(SETS), ", "))")
        set = SETS[set_name]
        println("##### set: $set_name #####")
        for (thickness, E_beam) in CASES
            case_tag = "$(thickness)cm_$(E_beam)MeV"
            println("=== $case_tag ===")
            rad = Dict(name => get_radiant(cs_cache, name, file, set.material, case_tag, thickness, E_beam)
                       for (name, file, _, _) in set.files)
            plot_case(set_name, set, case_tag, E_beam, rad)
        end
    end
    println("Done. Figures in $OUTDIR")
    return nothing
end

Base.invokelatest(main)
