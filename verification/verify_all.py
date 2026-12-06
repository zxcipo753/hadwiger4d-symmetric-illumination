"""Run the entire exact verification supplement using only Python's standard library."""
import os
from pathlib import Path
import subprocess
import sys

def main():
    if not __debug__ or sys.version_info<(3,10):
        raise SystemExit("Use Python 3.10 or newer with assertions enabled.")
    here=Path(__file__).resolve().parent
    scripts=("contact_types.py","sign_family.py","diagonal_examples.py","direction_examples.py",
             "single_edge.py","edge_mergers.py","tuned.py","fixed_deletion.py","adversarial.py",
             "quantitative.py","sliding.py","graphic.py","square_caps.py","incidence_margins.py","pair_widths.py","balanced_face.py","balanced_ridges.py","band_bounds.py","box_bounds.py","regional_normals.py","slice_bounds.py","thirteen_bounds.py","fourteen_bounds.py")
    for name in scripts:
        print(f"Checking {name}",flush=True)
        subprocess.run([sys.executable,"-I","-B","-c",
                        "import runpy,sys; sys.path.insert(0,sys.argv[1]); "
                        "target=sys.argv[2]; sys.argv[:]=[target]; runpy.run_path(target,run_name='__main__')",str(here),str(here/name)],
                       check=True,env={k:v for k,v in os.environ.items() if k!="PYTHONOPTIMIZE"})
    print("All exact certificates passed.",flush=True)
    if sys.platform in ("linux","darwin"):
        import resource
        usage=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
        byte_count=usage if sys.platform=="darwin" else usage*1024
        print(f"Largest child peak RSS: {byte_count/2**20:.1f} MiB",flush=True)

if __name__=="__main__":
    main()
