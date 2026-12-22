#!/usr/bin/env python3
"""fetch_real_gwdata.py — Download and verify real public LVK / GWOSC strain HDF5
and parameter-estimation posterior datasets for GW170817, GW190425, and GW230529_181500.

Sources:
  - IGWN / GWOSC public OSDF archive (https://osdf-director.osg-htc.org/gwdata/)
  - LIGO Document Control Center public releases (https://dcc.ligo.org/public/)
"""
import gzip
import hashlib
import json
import os
import subprocess
import sys
import tarfile
import time
import h5py
import numpy as np

from pathlib import Path
PKG_ROOT = Path(__file__).resolve().parent.parent
BASE_DIR = str(PKG_ROOT)
DATA_DIR = str(PKG_ROOT / "data" / "gwosc")
MANIFEST_PATH = str(PKG_ROOT / "data" / "data_manifest.json")

DATASET_SPECS = [
    {
        "id": "GW170817_H1_strain",
        "event": "GW170817",
        "kind": "strain_hdf5",
        "detector": "H1",
        "gps_merger": 1187008882.43,
        "filename": "H-H1_GWOSC_O2_4KHZ_R1-1187008512-4096.hdf5",
        "url": "https://osdf-director.osg-htc.org/gwdata/O2/strain.4k/hdf.v1/H1/1186988032/H-H1_GWOSC_O2_4KHZ_R1-1187008512-4096.hdf5",
    },
    {
        "id": "GW170817_L1_strain",
        "event": "GW170817",
        "kind": "strain_hdf5",
        "detector": "L1",
        "gps_merger": 1187008882.43,
        "filename": "L-L1_GWOSC_O2_4KHZ_R1-1187008512-4096.hdf5",
        "url": "https://osdf-director.osg-htc.org/gwdata/O2/strain.4k/hdf.v1/L1/1186988032/L-L1_GWOSC_O2_4KHZ_R1-1187008512-4096.hdf5",
    },
    {
        "id": "GW170817_PE_low_spin",
        "event": "GW170817",
        "kind": "posterior_dat_gz",
        "filename": "GW170817_low_spin_PhenomPNRT.dat.gz",
        "url": "https://dcc.ligo.org/public/0150/P1800061/011/low_spin_PhenomPNRT_posterior_samples.dat.gz",
    },
    {
        "id": "GW170817_PE_high_spin",
        "event": "GW170817",
        "kind": "posterior_dat_gz",
        "filename": "GW170817_high_spin_PhenomPNRT.dat.gz",
        "url": "https://dcc.ligo.org/public/0150/P1800061/011/high_spin_PhenomPNRT_posterior_samples.dat.gz",
    },
    {
        "id": "GW170817_PSDs",
        "event": "GW170817",
        "kind": "psd_dat",
        "filename": "GW170817_PSDs.dat",
        "url": "https://dcc.ligo.org/public/0150/P1800061/011/GW170817_PSDs.dat",
    },
    {
        "id": "GW170817_TGR_phenompnrt",
        "event": "GW170817",
        "kind": "tgr_tar_gz",
        "filename": "GW170817_TGR_phenompnrt.tar.gz",
        "url": "https://dcc.ligo.org/public/0150/P1800059/009/phenompnrt_posteriors.tar.gz",
    },
    {
        "id": "GW190425_L1_strain",
        "event": "GW190425",
        "kind": "strain_hdf5",
        "detector": "L1",
        "gps_merger": 1240215503.01,
        "filename": "L-L1_GWOSC_O3a_4KHZ_R1-1240211456-4096.hdf5",
        "url": "https://osdf-director.osg-htc.org/gwdata/O3a/strain.4k/hdf.v1/L1/1239416832/L-L1_GWOSC_O3a_4KHZ_R1-1240211456-4096.hdf5",
    },
    {
        "id": "GW190425_PE_P2000026",
        "event": "GW190425",
        "kind": "posterior_h5",
        "filename": "GW190425_P2000026_posterior_samples.h5",
        "url": "https://dcc.ligo.org/public/0165/P2000026/002/posterior_samples.h5",
    },
    {
        "id": "GW230529_L1_strain",
        "event": "GW230529_181500",
        "kind": "strain_hdf5",
        "detector": "L1",
        "gps_merger": 1369419318.74,
        "filename": "L-L1_GWOSC_O4a_4KHZ_R1-1369415680-4096.hdf5",
        "url": "https://osdf-director.osg-htc.org/gwdata/O4a/O4a_4KHZ_R1/STRAIN_HDF/L1/1368391680/L-L1_GWOSC_O4a_4KHZ_R1-1369415680-4096.hdf5",
    },
    {
        "id": "GW230529_PE_Zenodo10845779",
        "event": "GW230529_181500",
        "kind": "posterior_h5",
        "filename": "GW230529_posterior_samples.h5",
        "url": "https://osdf-director.osg-htc.org/gwdata/zenodo/ligo-virgo-kagra/2024/10845779/posterior_samples.h5",
    },
]


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def download_if_needed(url: str, dst: str) -> None:
    if os.path.exists(dst) and os.path.getsize(dst) > 1024:
        return
    tmp = dst + ".part"
    cmd = ["curl", "-4", "-fSL", "--http1.1", "--retry", "6", "--retry-all-errors", "--retry-delay", "2", "-C", "-", "--max-time", "300", "-o", tmp, url]
    subprocess.run(cmd, check=True)
    os.replace(tmp, dst)


def inspect_file(spec: dict, path: str) -> dict:
    info = {
        "bytes": os.path.getsize(path),
        "sha256": sha256_file(path),
    }
    kind = spec["kind"]
    if kind == "strain_hdf5":
        with h5py.File(path, "r") as f:
            st = f["strain/Strain"]
            xstart = float(st.attrs["Xstart"])
            xspacing = float(st.attrs["Xspacing"])
            n = int(st.shape[0])
            arr = st[:]
            n_nan = int(np.isnan(arr).sum())
            info["strain_meta"] = {
                "gps_start": xstart,
                "gps_end": xstart + n * xspacing,
                "dt_s": xspacing,
                "fs_hz": round(1.0 / xspacing, 3),
                "n_samples": n,
                "n_nan": n_nan,
                "contains_merger": bool(xstart <= spec["gps_merger"] <= xstart + n * xspacing),
            }
    elif kind == "posterior_h5":
        with h5py.File(path, "r") as f:
            keys = list(f.keys())
            info["h5_top_keys"] = keys
            groups = {}
            for k in keys:
                if isinstance(f[k], h5py.Group) and "posterior_samples" in f[k]:
                    groups[k] = {
                        "n_samples": int(len(f[k]["posterior_samples"])),
                        "has_psds": "psds" in f[k],
                    }
            info["posterior_groups"] = groups
    elif kind == "posterior_dat_gz":
        with gzip.open(path, "rt") as f:
            hdr = f.readline().strip().split()
            n = sum(1 for _ in f)
        info["n_samples"] = n
        info["columns"] = hdr
    elif kind == "psd_dat":
        with open(path, "r") as f:
            hdr = f.readline().strip()
            n = sum(1 for _ in f)
        info["header"] = hdr
        info["n_freq_bins"] = n
    elif kind == "tgr_tar_gz":
        with tarfile.open(path, "r:gz") as tf:
            names = [m.name for m in tf.getmembers() if not os.path.basename(m.name).startswith("._")]
        info["members"] = names
    return info


def main():
    os.makedirs(DATA_DIR, exist_ok=True)
    manifest = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "files": {},
    }
    for spec in DATASET_SPECS:
        dst = os.path.join(DATA_DIR, spec["filename"])
        t0 = time.time()
        print(f"[fetch] {spec['id']} -> {spec['filename']}", flush=True)
        download_if_needed(spec["url"], dst)
        meta = inspect_file(spec, dst)
        dt = time.time() - t0
        entry = dict(spec)
        entry.update(meta)
        manifest["files"][spec["id"]] = entry
        print(f"  OK ({meta['bytes']/1e6:.2f} MB, sha256={meta['sha256'][:16]}..., {dt:.1f}s)", flush=True)
    with open(MANIFEST_PATH, "w") as f:
        json.dump(manifest, f, indent=2)
    print(f"Saved manifest to {MANIFEST_PATH} ({len(manifest['files'])} real public files).")


if __name__ == "__main__":
    main()
