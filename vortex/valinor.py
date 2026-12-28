"""Copy rotor documents through a trusted local VALINOR project library."""
import argparse
import base64
import json
import os
from pathlib import Path
import subprocess
import tempfile
import uuid

from . import __version__
from .case import Case

LIMIT = 6*1024*1024


def document(raw):
    if len(raw)>LIMIT:
        raise ValueError("Use a document no larger than 6 MiB")
    def invalid(value):
        raise ValueError("Nonfinite document value "+value)
    data = json.loads(raw.decode("utf-8-sig"),parse_constant=invalid)
    if not isinstance(data,dict):
        raise ValueError("Expected a JSON document")
    kind = data.get("schema")
    if kind=="vortex.case/1":
        Case.parse(data)
    elif kind=="vortex.review/1":
        if not data.get("stages") or not data.get("inputs_sha256") or data["summary"]["converged"] is not True:
            raise ValueError("Incomplete steady review")
    elif kind=="vortex.comparison/1":
        if not isinstance(data.get("reviews"),list) or not 1<=len(data["reviews"])<=4:
            raise ValueError("Expected one to four reviews")
        for r in data["reviews"]:
            if not isinstance(r,dict) or r.get("schema")!="vortex.review/1":
                raise ValueError("Expected a Vortex review")
            document(json.dumps(r,allow_nan=False).encode())
    elif kind=="vortex.solid-comparison/1":
        if not data.get("rows") or not data.get("inputs_sha256") or not data.get("solid_case_sha256"):
            raise ValueError("Incomplete ANVIL comparison")
    elif data.get("application")=="Katana" and data.get("units")=="mm" and type(data.get("schema_version")) is int:
        kind="vortex.katana-copy/1"
    else:
        raise ValueError("Choose a Vortex case, results comparison, solid comparison or KATANA project copy")
    return kind,data


def invoke(action,project,*args,payload=b""):
    helper = Path(os.environ.get("VORTEX_VALINOR_BRIDGE",""))
    if not helper.is_absolute() or helper.suffix.lower()!=".exe" or not helper.is_file():
        raise ValueError("Set VORTEX_VALINOR_BRIDGE to the trusted absolute path of VortexBridge.exe")
    if project.suffix.lower()!=".valinor":
        raise ValueError("Choose a .valinor file")
    with tempfile.TemporaryDirectory(prefix="Vortex-") as scratch:
        try:
            result = subprocess.run([str(helper),action,scratch,str(project.resolve()),*map(str,args)],
                                    input=payload,capture_output=True,timeout=120)
        except subprocess.TimeoutExpired as exc:
            raise ValueError("Project operation timed out. Inspect any output before retrying.") from exc
    if result.returncode:
        raise ValueError(result.stderr.decode("utf8","replace").strip() or "Project operation failed")
    return json.loads(result.stdout)


def retrieve(project,key):
    entry = invoke("read",project,uuid.UUID(str(key)))
    raw = base64.b64decode(entry["data"],validate=True)
    kind,_ = document(raw)
    if kind!=entry["format"]:
        raise ValueError("Document and project types differ")
    return raw


def startup(project,key):
    if project.suffix.lower()==".valinor":
        entries = [e for e in invoke("list",project) if e["format"]=="vortex.case/1"]
        if key is None:
            if len(entries)!=1:
                raise ValueError("Use vortex.valinor list and choose a case with --document")
            key = entries[0]["id"]
        raw = retrieve(project,key)
    else:
        if key is not None:
            raise ValueError("Use --document only with a VALINOR project")
        raw = limited(project)
    kind,data = document(raw)
    if kind!="vortex.case/1":
        raise ValueError("Choose a Vortex operating case to launch")
    return Case.parse(data).data()


def limited(path):
    with path.open("rb") as f:
        return f.read(LIMIT+1)


def store(action,project,source,out=None,key=None,sequence=None,digest=None):
    if action not in ("create","add","revise"):
        raise ValueError("Unknown project operation")
    target = project if action=="create" else out
    if not target or target.suffix.lower()!=".valinor" or target.exists():
        raise ValueError("Choose a fresh .valinor output")
    if action=="revise" and (sequence is None or not digest or not key):
        raise ValueError("Supply the reviewed document ID, sequence and digest")
    raw = limited(source)
    kind,_ = document(raw)
    return invoke(action,project,target.resolve(),source.name,kind,key or "-",sequence or 0,
                  digest or "-",__version__,payload=raw)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    cmds=p.add_subparsers(dest="action",required=True)
    for name in ("list","create","add","revise","extract"):
        sub=cmds.add_parser(name)
        sub.add_argument("project",type=Path)
        if name in ("create","add","revise"):
            sub.add_argument("source",type=Path)
        if name in ("extract","revise"):
            sub.add_argument("--document",type=uuid.UUID,required=True)
        if name in ("add","revise","extract"):
            sub.add_argument("--out",type=Path,required=True)
        if name=="revise":
            sub.add_argument("--sequence",type=int,required=True)
            sub.add_argument("--digest",required=True)
    a=p.parse_args()
    try:
        if a.action=="list":
            value=invoke("list",a.project)
        elif a.action=="extract":
            raw=retrieve(a.project,a.document)
            with a.out.open("xb") as f:
                f.write(raw)
            value={"bytes":len(raw),"format":document(raw)[0]}
        else:
            opts=vars(a).copy()
            if "document" in opts:
                opts["key"]=opts.pop("document")
            value=store(**opts)
        print(json.dumps(value,indent=2))
    except (ValueError,KeyError,TypeError,OSError,RecursionError,subprocess.SubprocessError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
