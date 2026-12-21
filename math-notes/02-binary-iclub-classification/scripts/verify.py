from pathlib import Path
import tempfile, subprocess, sys, json
here = Path(__file__).resolve().parent
with tempfile.TemporaryDirectory() as tmp:
    data = Path(tmp)/"data"
    data.mkdir()
    subprocess.run([sys.executable, "-B", "-E", str(here/"incidence.py")], cwd=tmp, check=True)
    subprocess.run([sys.executable, '-B', '-E', str(here/'normal_forms.py')], cwd=tmp, check=True)
    for name in ('normal_forms.json',"clubscan.json","twoclubs.json","incidence.json"):
        if json.loads((data/name).read_text()) != json.loads((here/name).read_text()):
            raise SystemExit("Mismatch in "+name)
        print("Matched",name)
