# compare monte carlo vs radiant photon flux
# RIA_wrong is a cs file with weird normalization problem. RIA_new is the right one to use for comparison



using Revise
using Radiant
using JLD2
using XLSX
using PyPlot
pygui(false)

# ===================== SETTINGS =====================

const G4_FILES = Dict(
    "Penelope"   => joinpath(@__DIR__, "simulations", "Penelope_run01.xlsx"),
    "EMstandard" => joinpath(@__DIR__, "simulations", "EMstandard_run01.xlsx"),
)

const CS_FILES = Dict(
    "RIA_wrong"   => joinpath(@__DIR__, "cs_RIA_Au_0to1MeV_10KeVbinWidth_2026-07-22_01_34_30_636.jld2"),
    "RIA_new" => joinpath(@__DIR__, "cs_RIA_Au_0to1MeV_10KeVbinWidth_2026-08-12_14_06_58_603.jld2"),
    "noRIA" => joinpath(@__DIR__, "cs_noRIA_Au_0to1MeV_10KeVbinWidth_2026-07-21_23_14_06_341.jld2"),
)

const VARIANTS = ["RIA_wrong", "RIA_new", "noRIA"]
const CASES = nothing           # nothing = all cases, or e.g. ["0.1cm_0.15MeV", "5cm_1MeV"]
const PLOT_ELECTRONS = false    # true = add a second row with the electron flux

const BEAM_AREA_CM2 = 9960.04 # Geant4 simulation area
const NVOX = 100
const VOX = [1, cld(NVOX, 2), NVOX] # voxels shown: front, middle, back

const OUTDIR = joinpath(@__DIR__, "g4_comparison")
const RESULTS_DIR = joinpath(OUTDIR, "radiant_results")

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

function run_radiant(cs, thickness, E_beam)
    electron = Electron()
    positron = Positron()
    photon = Photon()
    cs.set_particles([electron, photon, positron])

    gold = Material("gold")
    gold.add_element("Au")

    geo = Geometry()
    geo.set_type("Cartesian")
    geo.set_dimension(1)
    geo.set_material_per_region([gold])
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
        "x"                 => Float64.(computation.get_voxels_position("x")),
        "dose"              => Float64.(computation.get_energy_deposition()),
        "energies"          => Float64.(computation.get_energies(photon)),
        "electron_energies" => Float64.(computation.get_energies(electron)),
        "photon_flux"       => Float64.(computation.get_flux(photon)[:, VOX]),
        "electron_flux"     => Float64.(computation.get_flux(electron)[:, VOX]),
        "group"             => group,
        "thickness"         => thickness,
    )
end

# Loads the saved result if it exists, otherwise runs Radiant and saves it
function get_radiant(cs_cache, variant, case, thickness, E_beam)
    mkpath(RESULTS_DIR)
    path = joinpath(RESULTS_DIR, "$(variant)_$(case).jld2")
    if isfile(path)
        println("  [$variant] $case: loaded cached Radiant result")
        return JLD2.load(path)["res"]
    end
    cs = get!(cs_cache, variant) do
        load_cs(CS_FILES[variant])
    end
    res = run_radiant(cs, thickness, E_beam)
    println("  [$variant] $case: ran Radiant (thickness $thickness cm, beam $E_beam MeV -> source group $(res["group"]) (midpoint $(res["energies"][res["group"]]) MeV))")
    JLD2.save(path, "res", res)
    return res
end

# ===================== GEANT4 =====================

# Reads energy column (A) and flux columns of one sheet
function read_g4_case(xf, name)
    sh = xf[name]
    col(c) = Float64.(coalesce.(sh["$(c)2:$(c)101"][:], 0.0))   # empty cells -> 0
    return (
        E     = col("A"),
        gamma = hcat(col("B"), col("D"), col("F")) .* BEAM_AREA_CM2,   # cells 1, 50, 100
        elec  = hcat(col("H"), col("J"), col("L")) .* BEAM_AREA_CM2,
    )
end

# ===================== PLOT =====================

const G4_STYLES  = [("Penelope", "black"), ("EMstandard", "gray")]
const RAD_STYLES = [("RIA_wrong", "red", "-."), ("RIA_new", "orange", "-"), ("noRIA", "blue", "--")]

# Draws one panel: all Geant4 and Radiant curves for voxel column i
function draw_panel!(ax, g4, rad, E_beam, lab, g4key, fluxkey, energykey, i, title;
                     fontsize=9, legend=false, skip=String[])
    for (name, color) in G4_STYLES
        haskey(g4, name) || continue
        ax.semilogy(g4[name].E, getfield(g4[name], g4key)[:, i], color=color, label="Geant4 $name")
    end
    for (variant, color, ls) in RAD_STYLES
        (haskey(rad, variant) && !(variant in skip)) || continue
        ax.semilogy(rad[variant][energykey], rad[variant][fluxkey][:, i], color=color, linestyle=ls, label="Radiant $variant")
    end
    ax.set_xlim(0, 1.05 * E_beam)
    ax.set_xlabel("Energy (MeV)")
    ax.set_ylabel("$lab / incident fluence")
    ax.set_title(title, fontsize=fontsize)
    legend && ax.legend(fontsize=8)
end

function plot_case(case, E_beam, g4, rad)
    quantities = [("Photon flux", :gamma, "photon_flux", "energies", "photon")]
    PLOT_ELECTRONS && push!(quantities, ("Electron flux", :elec, "electron_flux", "electron_energies", "electron"))
    titles = ["Voxel 1 (front)", "Voxel $(VOX[2]) (middle)", "Voxel $(VOX[3]) (back)"]

    # 3 voxels : start, middle, end
    fig, axs = subplots(length(quantities), 3, figsize=(15, 3.6 * length(quantities) + 1), squeeze=false)
    for (row, (lab, g4key, fluxkey, energykey, _)) in enumerate(quantities), i in 1:3
        draw_panel!(axs[row, i], g4, rad, E_beam, lab, g4key, fluxkey, energykey, i,
                    "$lab, $(titles[i])"; legend=(row == 1 && i == 1))
    end
    fig.suptitle("Gold $case")
    tight_layout()
    savefig(joinpath(OUTDIR, "spectra_$(case).png"), dpi=130)
    close(fig)

    # middle voxel 
    for (lab, g4key, fluxkey, energykey, tag) in quantities
        fig, ax = subplots(figsize=(9, 6))
        draw_panel!(ax, g4, rad, E_beam, lab, g4key, fluxkey, energykey, 2,
            "Gold $case: $lab, $(titles[2])"; fontsize=12, legend=true, skip=["RIA_wrong"])
        tight_layout()
        savefig(joinpath(OUTDIR, "spectra_$(case)_middle_$(tag).png"), dpi=150)
        close(fig)
    end
end

# ===================== MAIN =====================

function main()
    mkpath(OUTDIR)
    xfs = Dict(name => XLSX.readxlsx(path) for (name, path) in G4_FILES)
    index = XLSX.getdata(first(values(xfs))["Index"])[2:end, :] # skip header row
    cs_cache = Dict{String,Any}()

    for r in eachrow(index)
        case, thickness, E_beam = String(r[1]), Float64(r[2]), Float64(r[3])
        (CASES === nothing || case in CASES) || continue
        println("=== $case ===")

        g4  = Dict(name => read_g4_case(xf, case) for (name, xf) in xfs)
        rad = Dict(variant => get_radiant(cs_cache, variant, case, thickness, E_beam) for variant in VARIANTS)
        plot_case(case, E_beam, g4, rad)
    end
    println("Done. Figures in $OUTDIR")
    return nothing
end

Base.invokelatest(main)
