"""Interactive launcher. Python standard library only."""
import csv
import os
from pathlib import Path
import shutil
import subprocess
from datetime import datetime

ROOT = Path(__file__).resolve().parent

def numbers(prompt, low, high, default):
    while True:
        try:
            values = list(dict.fromkeys(int(x.strip()) for x in (input(prompt).strip() or default).split(',')))
            if values and all(low <= x <= high for x in values):
                return values
        except ValueError:
            pass
        print(f'Enter comma-separated integers from {low} to {high}.')

def path_input(prompt, default):
    return Path(input(prompt).strip().strip('"') or default).expanduser().resolve()

def find_executable():
    # Prefer the known project name, and only use Release x64 builds.
    candidates = [p for p in ROOT.rglob('*.exe')
                  if {'x64', 'release'} <= {part.lower() for part in p.relative_to(ROOT).parts[:-1]}
                  and not p.name.lower().endswith('.vshost.exe')]
    preferred = [p for p in candidates if p.stem.lower() == 'hpc_projecttemplate']
    if preferred:
        candidates = preferred
    if not candidates:
        raise SystemExit('No Release x64 executable found under the launcher folder. Build Release x64 and keep this script in the solution folder.')
    if len({p.name.lower() for p in candidates}) > 1:
        raise SystemExit('Multiple different Release x64 executables found. Keep only the project executable in the build folders.\n' + '\n'.join(map(str, candidates)))
    return max(candidates, key=lambda p: (p.stat().st_mtime_ns, str(p)))

def main():
    print('========== PARALLEL K-MEANS SEGMENTATION ==========')
    exe = find_executable()
    folder = path_input('Input folder (Enter for Data/Input): ', str(ROOT / 'Data' / 'Input'))
    if not folder.is_dir():
        raise SystemExit('Input folder not found.')
    extensions = {'.png','.jpg','.jpeg','.bmp','.tif','.tiff','.gif'}
    if not any(p.is_file() and p.suffix.lower() in extensions for p in folder.rglob('*')):
        raise SystemExit('No supported images found.')
    color = numbers('Color: 1 Grayscale, 2 RGB, 3 Both [1]: ',1,3,'1')[0]
    ks = numbers('K values (0 = automatic; e.g. 0,2,4,8) [4]: ',0,256,'4')
    limit = os.cpu_count() or 1
    print(f'Logical CPU count: {limit}')
    threads = numbers('OpenMP threads [1,2,4]: ',1,limit,','.join(str(x) for x in (1,2,4) if x<=limit))
    processes = numbers('MPI processes [1,2,4]: ',1,limit,','.join(str(x) for x in (1,2,4) if x<=limit))
    mpi = shutil.which('mpiexec')
    if not mpi:
        raise SystemExit('mpiexec not found. Install MS-MPI runtime and add it to PATH.')
    out = ROOT / 'Data' / 'Output'
    run_id = datetime.now().strftime('Run_%Y%m%d_%H%M%S_%f')
    run = out / run_id
    if folder == out or folder in out.parents:
        raise SystemExit('Input must not contain the output directory.')
    run.mkdir(parents=True)
    join = lambda values: ','.join(map(str,values))
    for index, p in enumerate(processes):
        print(f'\nLaunching {p} MPI processes...', flush=True)
        subprocess.run([mpi,'-n',str(p),str(exe),str(folder),str(run),str(color),join(ks),join(threads),str(int(index==0))],check=True)
    rows = []
    for p in processes:
        with (run / f'part_{p}.csv').open(encoding='utf-8-sig',newline='') as f:
            rows.extend(csv.DictReader(f))
    if not rows:
        raise SystemExit('No images were successfully processed.')
    def key(r): return tuple(r[x] for x in ('Image','ColorMode','RequestedK'))
    baselines = {key(r):float(r['MedianTimeMs']) for r in rows if r['Method']=='Sequential'}
    for r in rows:
        t=float(r['MedianTimeMs']); base=baselines[key(r)]
        r['RunID']=run_id
        r['Speedup']=f'{base/t:.8g}' if t>0 else ''
        r['EfficiencyPercent']=f'{100*base/t/int(r["Workers"]):.8g}' if t>0 else ''
    fields=['RunID']+[k for k in rows[0] if k!='RunID']
    target=out/'results.csv'
    if target.exists():
        with target.open(encoding='utf-8-sig',newline='') as f:
            if next(csv.reader(f),[])!=fields:
                raise SystemExit('Existing results.csv has a different schema. Rename it and rerun, or recover rows from part CSVs.')
    with target.open('a',encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields)
        if f.tell()==0: writer.writeheader()
        writer.writerows(rows)
    for p in processes: (run/f'part_{p}.csv').unlink()
    print(f'\nCompleted: {len(rows)} results.\nCSV: {target}\nImages: {run}')

if __name__=='__main__':
    try: main()
    except (OSError,subprocess.CalledProcessError) as e: raise SystemExit(str(e))
