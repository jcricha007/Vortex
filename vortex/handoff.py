"""Check a KATANA handoff ZIP and import its individual Vortex cases."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from zipfile import BadZipFile, ZipFile

import numpy as np

from .airfoil import profiles
from .anvil import verify_export
from .case import Case
from .katana import convert, use_checkout
from .sectionstudy import coordinates
from .surface import assembly


def digest(data):
    return hashlib.sha256(data).hexdigest()


def checked(archive):
    """Read bounded data only. Never extract or run archive-supplied code."""
    files = archive.infolist()
    if (not 2 <= len(files) <= 4096 or sum(f.file_size for f in files) > 256*1024**2
            or any(f.flag_bits & 1 or f.file_size > 96*1024**2 for f in files)):
        raise ValueError("Use an unencrypted handoff within the file and size limits")
    names = {f.filename for f in files}
    manifests = [n for n in names if n.split("/")[-1]=="SHA256SUMS"]
    if len(names)!=len(files) or len(manifests)!=1:
        raise ValueError("Use one SHA256SUMS and unique archive members")
    base = manifests[0][:-len("SHA256SUMS")]
    records = {}
    for line in archive.read(manifests[0]).decode("utf-8-sig").splitlines():
        sha, name = line.split("  ",1)
        if (not re.fullmatch("[a-f0-9]{64}",sha) or name in records or "\\" in name
                or any(s in ("",".","..") for s in name.split("/"))):
            raise ValueError("Invalid handoff checksum entry")
        records[name] = sha
    if names != {base+key for key in records} | set(manifests):
        raise ValueError("Checksum list must cover every handoff member")
    for name,sha in records.items():
        if digest(archive.read(base+name))!=sha:
            raise ValueError("Handoff checksum mismatch for "+name)
    return base, len(records)


def check_profiles(folder,case,receipt):
    sections = profiles(folder/"cad")
    with (folder/"Profiles"/"index.csv").open(encoding="utf-8-sig",newline="") as f:
        rows = list(csv.DictReader(f))
    offset = receipt["root_offset_mm"]*.001/case.radius_m
    for i,(row,s,(r,chord,twist)) in enumerate(zip(rows,sections,case.sections,strict=True)):
        file = f"section-{i:03d}.dat"
        data = (folder/"Profiles"/file).read_bytes()
        if (row["station"]!=str(i) or row["profile_dat"]!=file
                or row["source_xy"]!=f"../cad/profiles-xy/{i:03d}.csv"
                or row["profile_sha256"]!=s["sha256"] or row["profile_dat_sha256"]!=digest(data)):
            raise ValueError(f"Station {i} profile identity mismatch")
        values = [float(row[k]) for k in ("blade_fraction","r_over_R","shaft_radius_mm",
                                         "chord_mm","twist_deg","collective_deg","total_pitch_deg")]
        expected = [s["radius"],r,r*case.radius_m*1000,chord*1000,twist,case.collective_deg,
                    twist+case.collective_deg]
        if (not np.allclose(values,expected,rtol=1e-10,atol=1e-10)
                or abs(offset+(1-offset)*s["radius"]-r)>1.e-10):
            raise ValueError(f"Station {i} projection mismatch")
        text = coordinates(folder,dict(s,index=i,chord_mm=chord*1000,radius=r))
        actual = np.loadtxt(io.BytesIO(data),skiprows=1)
        want = np.loadtxt(io.StringIO(text),skiprows=1)
        if actual.shape!=want.shape or not np.allclose(actual,want,rtol=0.,atol=1e-12):
            raise ValueError(f"Station {i} normalized outline mismatch")
    return len(rows)


def import_bundle(path,out,*,native=False):
    if out.exists():
        raise ValueError("Choose an unused handoff directory")
    if path.stat().st_size > 256*1024**2:
        raise ValueError("Handoff exceeds 256 MiB")
    raw = path.read_bytes()
    out.parent.mkdir(parents=True,exist_ok=True)
    with ZipFile(io.BytesIO(raw)) as archive, TemporaryDirectory(dir=out.parent) as tmp:
        base,count = checked(archive)
        def read(name):
            return archive.read(base+name)
        index = json.loads(read("Import-checks.json"))
        entries = index["cases"]
        if (index["schema"]!="vortex.katana/1" or not 1<=len(entries)<=32 or
                len({x["name"].casefold() for x in entries})!=len(entries)):
            raise ValueError("Expected 1 to 32 distinct KATANA case names")
        root = Path(tmp)/"import"
        results = []
        for row in entries:
            name = row["name"]
            if (not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_-]{0,79}",name)
                    or re.fullmatch(r"(?i:con|prn|aux|nul|com[0-9]|lpt[0-9])",name)
                    or row["case_file"]!=f"Cases/{name}/case.json"
                    or row["profile_index"]!=f"Cases/{name}/Profiles/index.csv"
                    or not re.fullmatch(r"[a-zA-Z0-9_-]+\.katana",row["source"])):
                raise ValueError("Invalid handoff case path")
            folder = root/name
            def copy(file):
                target = folder/file
                target.parent.mkdir(parents=True,exist_ok=True)
                target.write_bytes(read(f"Cases/{name}/"+file))
            for file in ("case.json","katana.json","cad/manifest.json","cad/geometry.step",
                         "cad/sections-assembly.csv","Profiles/index.csv"):
                copy(file)
            case = Case.read(folder/"case.json")
            if case.secondary is not None:
                raise ValueError("Import each rotor as an isolated case")
            receipt = verify_export(folder,case)
            rings = assembly(case,folder/"cad")
            for i in range(len(case.sections)):
                copy(f"Profiles/section-{i:03d}.dat")
                copy(f"cad/profiles-xy/{i:03d}.csv")
            stations = check_profiles(folder,case,receipt)
            expected = dict(blade_count=case.blade_count,projected_radius_m=case.radius_m,
                            rotation=case.rotation,rpm_fixture=case.rpm,collective_deg_fixture=case.collective_deg,
                            cutout_r_R=case.root,effective_profiles=stations,
                            **{k:receipt[k] for k in ("geometry_hash","cad_pose_hash","step_sha256")})
            if any(row[k]!=v for k,v in expected.items()):
                raise ValueError("Import checks disagree with "+name)
            project = read("Projects/"+row["source"])
            if native:
                other,posed,source,_,_ = convert(json.loads(project))
                if (other!=case or any(source[k]!=receipt[k] for k in ("geometry_hash","cad_pose_hash"))
                        or np.shape(posed)!=np.shape(rings)
                        or not np.allclose(posed,rings,rtol=0,atol=1.e-10)):
                    raise ValueError("Native projection or pose differs for "+name)
            (folder/"source.katana").write_bytes(project)
            results.append(dict(name=name,source_sha256=digest(project),**expected))
        report = dict(schema="vortex.handoff/1",archive_sha256=digest(raw),checked_files=count,
                      native_checked=native,cases=results,
                      scope="Imported RPM and pitch are geometry fixtures. Rebuild changed poses before analysis.")
        (root/"handoff.json").write_text(json.dumps(report,allow_nan=False,indent=2)+"\n",encoding="utf8")
        root.rename(out)
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("zip",type=Path)
    p.add_argument("--native",action="store_true",help="reproduce the pose in installed KATANA")
    p.add_argument("--katana-root",type=Path,help="trusted KATANA checkout, implies --native")
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    try:
        if args.katana_root:
            use_checkout(args.katana_root)
        report = import_bundle(args.zip,args.out.resolve(),native=args.native or bool(args.katana_root))
        print(report["checked_files"],"checksums,",len(report["cases"]),"isolated rotors")
        print(report["scope"])
    except (OSError,ValueError,TypeError,KeyError,IndexError,AttributeError,ArithmeticError,
            BadZipFile,csv.Error,RuntimeError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
