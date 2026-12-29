# Optional cross-check of generic-polar runs. Use Julia with CCBlade.jl installed.
using CCBlade, DelimitedFiles
function generic(alpha, Re, mach)
    cl = clamp(2pi*alpha, -1.2, 1.2)
    return (cl, 0.012 + 0.018*cl^2)
end

function compare(path)
    data, labels = readdlm(path, ',', Float64, header=true)
    column(name) = data[:, only(findall(==(name), vec(labels)))]
    B = Int(column("blades")[1])
    rotor = Rotor(column("root_m")[1], column("radius_m")[1], B, tip=PrandtlTip())
    r = column("r_m")
    sections = Section.(r, column("chord_m"), deg2rad.(column("pitch_deg")), Ref(generic))
    op = OperatingPoint.(column("axial_m_s"), column("omega_rad_s") .* r, column("rho"))
    out = solve.(Ref(rotor), sections, op)
    println("r_m,dT_dr_N_m,dQ_dr_Nm_m")
    for (radius, elem) in zip(r, out)
        println(join((radius,B*elem.Np,B*radius*elem.Tp), ","))
    end
end
compare(only(ARGS))
