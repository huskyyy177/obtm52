"""Reproduce the OBTM local bounds. Standard library + a C++20 compiler."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

from research.phase2 import good_masks, witness_report
from research.replay import case_from_row, prepare

ROOT = Path(__file__).resolve().parent
BUILD = ROOT/'build'
RESULT = ROOT/'results'
DATA = ROOT/'data'/'all_l12.tsv'
L12_SHA = 'd59612ccb41291c77ff95c4eb5553387d55348697c1bb3eebaf489ac8a28ed54'
# First joint-tail row, first even-sign row, and all six A splits in a
# maximum-size (6 x 10 x 7) joint-tail fiber. Indices are zero-based.
SUITE = [(0,0,7,3), (5,0,21,3)] + [(18846,0,r,4) for r in (7,9,27,29,31,34)]


def binary(name):
    BUILD.mkdir(exist_ok=True)
    exe = BUILD/(name+('.exe' if os.name=='nt' else ''))
    source = ROOT/'src'/(name+'.cpp')
    deps = [source, ROOT/'src'/'geometry.hpp']
    if name in ('cover','family_cuts','paired_axis_cover','shell_support'):
        deps.append(ROOT/'src'/'matching_support.hpp')
    if name in ('signed_eliminate','sphere_eliminate','sphere_metric','check_signed_tree','bounded_shell','path_cuts','join_axes'):
        deps.extend(ROOT/'src'/h for h in ('signed_eliminate.hpp','wing_matching.hpp'))
    if name in ('family_cuts','replay_coarse'):
        deps.append(ROOT/'src'/'return_geometry.hpp')
    if name in ('phase1_routes','partition_rows','coarse_routes','remaining_rows','residual_dag','path_cuts','residual_sizes','orbit_flags','partition_cover','audit_wave'):
        deps.extend(ROOT/'src'/h for h in ('phase1_codec.hpp','phase1_distance.hpp','return_geometry.hpp'))
    if name in ('sphere_metric','return_meet','paired_axis_cover','alternate_matchings','split_entry'):
        deps.append(ROOT/'src'/'return_meet.hpp')
    if name in ('sphere_metric','full_return_cuts','return_meet','paired_axis_cover','alternate_matchings','split_entry'):
        deps.append(ROOT/'src'/'return_geometry.hpp')
    if name in ('intersect_dag','signed_eliminate','exception_returns','entrance_cover','alternate_matchings','split_entry'):
        deps.append(ROOT/'src'/'wing_matching.hpp')
    if name in ('prefix_joint','coarse_census','remaining_rows','shorter_obligations'):
        deps.append(ROOT/'src'/'phase1_hist.hpp')
    if name in ('axis_tail','prefix_joint','phase1_decode','coarse_census','shorter_obligations'):
        deps.append(ROOT/'src'/'phase1_codec.hpp')
    if not exe.exists() or any(p.stat().st_mtime_ns>exe.stat().st_mtime_ns for p in deps):
        compiler = os.environ.get('CXX', 'g++')
        if os.name == 'nt' and exe.exists():
            # Windows locks an image throughout a long replay. Give a new build
            # its own name so a concurrent search can still use the previous one.
            fingerprint = hashlib.sha256(compiler.encode())
            for dep in deps:
                fingerprint.update(hashlib.sha256(dep.read_bytes()).digest())
            cache = BUILD / 'tool-versions'
            cache.mkdir(exist_ok=True)
            exe = cache / f'{name}-{fingerprint.hexdigest()[:20]}.exe'
            if exe.is_file():
                return exe
        with tempfile.TemporaryDirectory(dir=exe.parent) as stage:
            candidate = Path(stage) / exe.name
            subprocess.run([compiler, '-std=c++20', '-O3', '-Wall', '-Wextra',
                            '-Wpedantic', source, '-o', candidate], check=True)
            try:
                os.replace(candidate, exe)
            except PermissionError:
                # A concurrent build of this version may already be running.
                if not exe.is_file() or any(dep.stat().st_mtime_ns > exe.stat().st_mtime_ns for dep in deps):
                    raise
    return exe


def write_json(path, value):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(value,indent=2,ensure_ascii=True)+'\n',encoding='ascii',newline='\n')


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding='ascii'))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    group = ap.add_mutually_exclusive_group()
    group.add_argument('--all',action='store_true',help='rebuild all bundled certificates')
    group.add_argument('--row',type=int,help='zero-based row of generated joint12.tsv')
    ap.add_argument('--axis',type=int,choices=range(3),default=0)
    ap.add_argument('--rank',type=int,choices=range(35),help='split rank; required with --row')
    ap.add_argument('--depth',type=int,choices=range(1,13),default=3,help='matching consistency depth for --row')
    ap.add_argument('--cap',type=int,default=20000,help='maximum candidate phase-1 words')
    ap.add_argument('--write-reference',action='store_true',help='publish suite outputs to certificates/ and results/')
    args = ap.parse_args()
    if (args.row is None)!=(args.rank is None) or (args.row is not None and args.row<0):
        ap.error('--row and --rank must be supplied together, with a nonnegative row')
    if not 1<=args.cap<=1000000:
        ap.error('word cap must be 1..1000000')
    if args.write_reference and (not args.all or args.cap!=20000):
        ap.error('only the full standard suite can replace bundled results')
    if digest(DATA.read_bytes())!=L12_SHA:
        raise ValueError('upstream L12 table checksum mismatch')
    axes = BUILD/'axes'
    subprocess.run([binary('axis_tail'),DATA,axes],check=True)
    goods,sizes = good_masks(4)
    negative = witness_report(goods,sizes)
    write_json(BUILD/'fixed_endpoint.json',negative)
    cases = SUITE if args.all else (SUITE[:1] if args.row is None else [(args.row,args.axis,args.rank,args.depth)])
    manifest=[]
    for row,axis,rank,depth in cases:
        name=f'r{row}_a{axis}_s{rank}'
        case=case_from_row(axes/'joint12.tsv',row,axis,rank)
        work=BUILD/name; work.mkdir(exist_ok=True)
        wordfile=work/'words.tsv'
        subprocess.run([binary('short_words'),axes/'joint12.tsv',str(row),str(args.cap),wordfile,
                        str(axis),str(rank)],check=True)
        replay=prepare(case,wordfile,work,goods,(axis,))
        coverage=subprocess.run([binary('cover'),work/'good4.tsv',work/'transfers.tsv',str(case[2]),
                                 work/'cover.json',str(depth)])
        if coverage.returncode==2:
            print(f'{name}: INCONCLUSIVE. The surviving cuts do not constitute a counterexample.')
            return 2
        coverage.check_returncode()
        cover=read_json(work/'cover.json')
        if not cover['all_matchings_certified']:
            raise ValueError('invalid successful coverage report')
        words=wordfile.read_bytes().replace(b'\r\n',b'\n')
        rec={'id':name,'row':row,'distinguished_axis':axis,'split_rank':rank,**replay,
             'p1_distance':12,'p2_max':4,'words_sha256':digest(words),'coverage':cover}
        write_json(work/'result.json',rec)
        manifest.append((rec,words))
        print(f"{name}: all matchings PASS, residual {cover['residual_by_round']}",flush=True)
    if args.write_reference:
        from scope import summary
        cert=ROOT/'certificates'; cert.mkdir(exist_ok=True)
        for rec,words in manifest:
            (cert/(rec['id']+'.tsv.gz')).write_bytes(gzip.compress(words,mtime=0))
        write_json(RESULT/'families.json',[r for r,_ in manifest]); write_json(RESULT/'fixed_endpoint.json',negative)
        write_json(RESULT/'axis_tail.json',read_json(axes/'axis_tail.json'))
        write_json(RESULT/'scope.json',summary([r for r,_ in manifest],axes/'joint12.tsv'))
    return 0


if __name__=='__main__':
    raise SystemExit(main())
