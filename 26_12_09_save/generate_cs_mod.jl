# generate cross sections. jld2 file with parameters for name

using Revise
using Radiant
using DelimitedFiles
using Dates
using QuadGK
using JLD2

# ============ PARAMETERS ======================
material_name     = "Cu"     
use_ria           = false           # true = RIA, false = noRIA     
number_of_groups  = 60
upper_Ei_midpoint = 0.3             # MeV
cutoff_E          = 0.0005           # MeV
extra_tag         = ""   # exta tag. "" for empty
# ===============================================

materials = Dict(
    "Au" => Gold(),
    "Cu" => Copper(),
)
material = materials[material_name]

# Define particles ---------------
electron = Electron()
positron = Positron()
photon = Photon()

# set group structure
bin_width = (upper_Ei_midpoint - cutoff_E) / (number_of_groups - 0.5)
println("bin width = ", bin_width, "MeV")

cs = Cross_Sections()
cs.set_source("physics-models")
cs.set_materials([material])
cs.set_particles([electron,photon,positron])
cs.set_group_structure("linear",number_of_groups,upper_Ei_midpoint,cutoff_E) 
# linear, number of groups, midpoint energy of the highest-energy group (MeV), cutoff energy (lower bound of the lowest-energy group, MeV)

# Compton / RIA ---------------
compton_interaction = Compton()
if use_ria
    compton_interaction.model = "impulse_approximation"
    compton_interaction.is_subshells_dependant = true # ria needs subshell depedency
end

cs.set_interactions([
                    Elastic_Collision(),Inelastic_Collision(),Bremsstrahlung(),Annihilation(),
        compton_interaction
                    ,Rayleigh(),Photoelectric(),Pair_Production(),Relaxation()
]) 
cs.set_legendre_order(7)
cs.build()

# Nom de fichier ---------------
ria_tag   = use_ria ? "RIA" : "noRIA"
timestamp = Dates.format(now(), "yyyymmdd_HHMMSS")
bw_str    = replace(string(round(bin_width, sigdigits=4)), "." => "p")
ei_str    = replace(string(upper_Ei_midpoint), "." => "p")
extra_str = isempty(extra_tag) ? "" : "_$(extra_tag)"

filename = "cs_$(material_name)_$(ria_tag)_$(ei_str)MeV_bw$(bw_str)MeV_$(timestamp)$(extra_str).jld2"

JLD2.save(filename, Dict("xs_full" => cs))
println("Sauvegardé : ", filename)

println("bin width = ", bin_width, "MeV")



