"""OpenCFD simpleFoam dictionaries for one isolated rotor."""


def dictionaries(c, resolution):
    files = {}

    def add(path, body, kind="dictionary"):
        name = path.split("/")[-1]
        files[path] = ("FoamFile\n{\n    version 2.0;\n    format ascii;\n"
                       f"    class {kind};\n    object {name};\n}}\n\n{body.strip()}\n")

    r = c.radius_m
    d = 3*r*c.domain_scale
    n = round(3*resolution*c.domain_scale)
    vertices = " ".join(f"({x} {y} {z})" for z in (-d, 2*d)
                        for x, y in [(-d,-d), (d,-d), (d,d), (-d,d)])
    add("system/blockMeshDict", f"""
scale 1;
vertices ({vertices});
blocks (hex (0 1 2 3 4 5 6 7) ({2*n} {2*n} {3*n}) simpleGrading (1 1 1));
edges ();
boundary
(
    inlet {{ type patch; faces ((0 3 2 1)); }}
    outlet {{ type patch; faces ((4 5 6 7)); }}
    sides {{ type patch; faces ((0 1 5 4) (1 2 6 5) (2 3 7 6) (3 0 4 7)); }}
);
mergePatchPairs ();
""")
    add("system/snappyHexMeshDict", f"""
castellatedMesh true;
snap true;
addLayers true;
geometry
{{
    rotor.stl {{ type triSurfaceMesh; name rotor; }}
    nearWake
    {{
        type searchableCylinder;
        point1 (0 0 {-0.3*r});
        point2 (0 0 {2*r});
        radius {1.25*r};
    }}
}}
castellatedMeshControls
{{
    maxLocalCells 5000000;
    maxGlobalCells 8000000;
    minRefinementCells 0;
    maxLoadUnbalance 0.1;
    nCellsBetweenLevels 3;
    features ();
    refinementSurfaces
    {{
        rotor {{ level (5 6); patchInfo {{ type wall; }} }}
    }}
    resolveFeatureAngle 25;
    refinementRegions
    {{
        nearWake {{ mode inside; levels ((1e15 1)); }}
        rotor {{ mode distance; levels (({.025*r} 4) ({.10*r} 3) ({.20*r} 2)); }}
    }}
    locationInMesh ({.123*r} {.057*r} {-1.833*r});
    allowFreeStandingZoneFaces true;
}}
snapControls
{{
    nSmoothPatch 4;
    tolerance 1.5;
    nSolveIter 50;
    nRelaxIter 8;
    nFeatureSnapIter 12;
    implicitFeatureSnap true;
    explicitFeatureSnap false;
    multiRegionFeatureSnap false;
}}
addLayersControls
{{
    relativeSizes true;
    layers {{ rotor {{ nSurfaceLayers 4; }} }}
    expansionRatio 1.2;
    finalLayerThickness 0.35;
    minThickness 0.08;
    nGrow 0;
    featureAngle 65;
    nRelaxIter 5;
    nSmoothSurfaceNormals 3;
    nSmoothNormals 5;
    nSmoothThickness 10;
    maxFaceThicknessRatio 0.5;
    maxThicknessToMedialRatio 0.3;
    minMedialAxisAngle 90;
    nBufferCellsNoExtrude 0;
    nLayerIter 50;
}}
meshQualityControls
{{
    maxNonOrtho 65;
    maxBoundarySkewness 10;
    maxInternalSkewness 4;
    maxConcave 80;
    minVol {1e-14*r**3};
    minTetQuality 1e-12;
    minArea -1;
    minTwist 0.02;
    minDeterminant 0.001;
    minFaceWeight 0.05;
    minVolRatio 0.01;
    minTriangleTwist -1;
    nSmoothScale 4;
    errorReduction 0.75;
}}
writeFlags (layerSets layerFields);
mergeTolerance 1e-7;
""")
    add("system/topoSetDict", f"""
actions
(
    {{
        name rotating;
        type cellSet;
        action new;
        source cylinderToCell;
        p1 (0 0 {-.28*r});
        p2 (0 0 {.28*r});
        radius {1.18*r};
    }}
    {{
        name rotorZone;
        type cellZoneSet;
        action new;
        source setToCellZone;
        set rotating;
    }}
);
""")
    add("constant/MRFProperties", f"""
shaft
{{
    cellZone rotorZone;
    active yes;
    origin (0 0 0);
    axis (0 0 1);
    omega constant {c.rotation*c.omega};
    nonRotatingPatches ();
}}
""")
    add("constant/transportProperties",
        f"transportModel Newtonian;\nnu [0 2 -1 0 0 0 0] {c.viscosity_m2_s};")
    add("constant/turbulenceProperties", """
simulationType RAS;
RAS
{
    RASModel kOmegaSST;
    turbulence on;
    printCoeffs on;
}
""")
    add("system/controlDict", f"""
application simpleFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 1500;
deltaT 1;
writeControl timeStep;
writeInterval 100;
purgeWrite 3;
writeFormat ascii;
writePrecision 10;
writeCompression off;
runTimeModifiable false;
functions
{{
    rotorLoads
    {{
        type forces;
        libs ("libforces.so");
        patches (rotor);
        rho rhoInf;
        rhoInf {c.density_kg_m3};
        CofR (0 0 0);
        writeControl timeStep;
        writeInterval 1;
    }}
    yPlus
    {{
        type yPlus;
        libs ("libfieldFunctionObjects.so");
        writeControl writeTime;
    }}
}}
""")
    add("system/fvSchemes", """
ddtSchemes { default steadyState; }
gradSchemes { default cellLimited Gauss linear 1; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss linearUpwind grad(U);
    div(phi,k) bounded Gauss upwind;
    div(phi,omega) bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear limited 0.5; }
interpolationSchemes { default linear; }
snGradSchemes { default limited 0.5; }
wallDist { method meshWave; }
""")
    add("system/fvSolution", """
solvers
{
    p { solver GAMG; tolerance 1e-8; relTol 0.05; smoother GaussSeidel; }
    "(U|k|omega)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0.1; }
}
SIMPLE
{
    nNonOrthogonalCorrectors 1;
    consistent yes;
    residualControl { p 1e-5; U 1e-6; "(k|omega)" 1e-6; }
}
relaxationFactors { fields { p 0.25; } equations { U 0.6; k 0.55; omega 0.55; } }
""")
    def field(name, dims, val, blade, outer, inlet=None, outlet=None):
        kind = "volVectorField" if name == "U" else "volScalarField"
        add("0/" + name, f"""
dimensions [{dims} 0 0 0 0];
internalField uniform {val};
boundaryField
{{
    rotor {{ type {blade}; }}
    inlet {{ type {inlet or outer}; }}
    sides {{ type {outer}; }}
    outlet {{ type {outlet or outer}; }}
}}
""", kind)

    axial = f"(0 0 {c.axial_m_s})"
    velocity = "pressureInletOutletVelocity; value uniform (0 0 0)"
    pressure = "totalPressure; p0 uniform 0; value uniform 0"
    field("U", "0 1 -1", axial, "noSlip", velocity,
          f"fixedValue; value uniform {axial}" if c.axial_m_s else velocity)
    field("p", "0 2 -2", 0, "zeroGradient", pressure,
          "zeroGradient" if c.axial_m_s else pressure, "fixedValue; value uniform 0")
    k = 1.5*(.005*c.tip_speed)**2
    for name, dims, val in [("k", "0 2 -2", k), ("omega", "0 0 -1", k**.5/(.09**.25*.07*r))]:
        wall = "kqRWallFunction" if name == "k" else "omegaWallFunction"
        field(name, dims, val, f"{wall}; value uniform {val}",
              f"inletOutlet; inletValue uniform {val}; value uniform {val}")
    field("nut", "0 2 -1", 0, "nutkWallFunction; value uniform 0", "calculated; value uniform 0")
    return files
