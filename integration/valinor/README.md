# VALINOR project exchange

Vortex runs by itself. Open a saved case without starting a calculation.

```powershell
python -m vortex serve --project examples/hover.json
```

For portable VALINOR projects, use a trusted Windows x64 .NET 10 SDK and
an existing build of Valinor.Projects. The optional bridge references the
host's local library. No host sources, signing keys or binaries are distributed
with Vortex. From the Vortex root, adjust the first path to your checkout.

```powershell
$projects = (Resolve-Path ..\VALINOR\src\Valinor.Projects\bin\Release\net10.0-windows\Valinor.Projects.dll).Path
dotnet build integration/valinor/VortexBridge.csproj -c Release "-p:ValinorProjects=$projects"
$env:VORTEX_VALINOR_BRIDGE = (Resolve-Path integration/valinor/bin/Release/net10.0-windows/VortexBridge.exe).Path
python -m unittest tests.test_valinor
```

## Work on copies

```powershell
python -m vortex.valinor create Rotor.valinor examples/hover.json
python -m vortex.valinor add Rotor.valinor example.katana --out Blade.valinor
python -m vortex.valinor add Blade.valinor review.json --out Study.valinor
python -m vortex.valinor list Study.valinor
python -m vortex serve --project Study.valinor
```

Use --document with the case ID if multiple Vortex cases are present.
The server opens the selected case on loopback. It serves a single validated
case through a random startup URL. It accepts no project or executable paths
from the browser. Use **Save case** in the workbench and write a new project
copy to retain edits. Use the ID, sequence and digest printed by list.

```powershell
python -m vortex.valinor revise Study.valinor updated.json --document $id --sequence $sequence --digest $digest --out Next.valinor
python -m vortex.valinor extract Next.valinor --document $id --out recovered.json
```

The helper saves a named revision before replacing a matching document.
Every output needs a new name. The original project and unrelated documents
stay intact. Projects retain the bytes of Vortex cases, KATANA project copies,
ANVIL solid comparison reports and single or combined reviews up to 6 MiB
each. Copies belong to Vortex. Extract a KATANA file before importing it
through **Geometry** and use [Results](../../docs/results.md) for a matched
review. A stored attachment does not update another document or run CAD.
The signed application catalog, embedded editor and live host callbacks
need a separate host integration. The portable project path works without them.
