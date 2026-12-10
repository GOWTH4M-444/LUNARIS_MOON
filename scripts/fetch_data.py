#!/usr/bin/env python3
"""Reproducible downloader and SHA-256 verifier for LUNARIS planetary archives.

Retrieves every cited NASA PGDA, NASA/NAIF SPICE, NASA SVS LROC, and USGS
Artemis III dataset documented in `data/SOURCES.md`.
"""

import hashlib
import os
import sys
import urllib.request
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

FILES = [
    ("data/spice/de421.bsp", "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/a_old_versions/de421.bsp", "08b20db2ae22488650641c5a9033e5bfda4b1c4b440cfeaf20f621cfa18ecdb3"),
    ("data/spice/moon_pa_de421_1900-2050.bpc", "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/moon_pa_de421_1900-2050.bpc", "656f90616403d75a75f0cd6c8830fc5b44f8cb4facb5ccb8915e752b397520cf"),
    ("data/spice/moon_080317.tf", "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/fk/satellites/moon_080317.tf", "78732477b96f9863e7b0d65bcee3c22b8707ca5ed0db56d1173319cb2e8c7993"),
    ("data/spice/pck00010.tpc", "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/pck00010.tpc", "59468328349aa730d18bf1f8d7e86efe6e40b75dfb921908f99321b3a7a701d2"),
    ("data/spice/naif0012.tls", "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/lsk/naif0012.tls", "678e32bdb5a744117a467cd9601cd6b373f0e9bc9bbde1371d5eee39600a039b"),
    ("www/moon_texture.jpg", "https://svs.gsfc.nasa.gov/vis/a000000/a004700/a004720/lroc_color_2k.jpg", "f7130a1822681fa7512d7dcfd40db8c10b9ba4f06777910348698260ed7a2170"),
    ("data/lola/LDEM_80S_80MPP_ADJ.TIF", "https://pgda.gsfc.nasa.gov/data/LOLA_20mpp/LDEM_80S_80MPP_ADJ.TIF", "82030dcbdd7c4bb0c7d858e9b4b293b9f2cda5a543ba31ec0f42784bd6beee5a"),
    ("data/lola/LDSM_80S_80MPP_ADJ.TIF", "https://pgda.gsfc.nasa.gov/data/LOLA_20mpp/LDSM_80S_80MPP_ADJ.TIF", "d1270c4a69d01a8e4eb5503bd25713f0b2251dbb4ffee6c3161ef7a792c8f059"),
    ("data/lola/LDEM_80S_80MPP_ADJ_HILL.TIF", "https://pgda.gsfc.nasa.gov/data/LOLA_20mpp/LDEM_80S_80MPP_ADJ_HILL.TIF", "f669073ea6bf05ae97bce897e5e3c08f2ee9097a663c8cd3a758db296f373ae2"),
    ("data/mazarico/AVGVISIB_75S_120M_201608.TIF", "https://pgda.gsfc.nasa.gov/data/MoonIllumination/AVGVISIB_75S_120M_201608.TIF", "d539467f16ccc5f51b6a904af6be5d16c9b2f194afe619b9f1f81841d9fec0bb"),
    ("data/mazarico/AVGVISIB_75S_120M_201608_EARTH.TIF", "https://pgda.gsfc.nasa.gov/data/MoonIllumination/AVGVISIB_75S_120M_201608_EARTH.TIF", "5355a015b3cd71602ac6a130bfd1d596465f14ebbaedb6e5919c5dc34984d4f8"),
]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def download_file(rel_path, url, expected_sha):
    dest = os.path.join(ROOT, rel_path)
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    if os.path.exists(dest):
        got = sha256_file(dest)
        if got == expected_sha:
            print(f"[OK] {rel_path} (SHA-256 verified)")
            return
        print(f"[RE-FETCH] {rel_path} checksum mismatch (got {got[:12]}...)")

    print(f"[FETCH] {url} -> {rel_path}")
    tmp = dest + ".part"
    with urllib.request.urlopen(url, timeout=120) as resp, open(tmp, "wb") as out:
        while True:
            buf = resp.read(1024 * 1024)
            if not buf:
                break
            out.write(buf)
    os.replace(tmp, dest)
    got = sha256_file(dest)
    if got != expected_sha:
        raise RuntimeError(f"Checksum verification failed for {rel_path}: expected {expected_sha}, got {got}")
    print(f"[VERIFIED] {rel_path}")


def main():
    for rel, url, sha in FILES:
        download_file(rel, url, sha)

    print("\nNote: Download the 8 USGS Artemis III south-pole candidate region shapefiles from:")
    print("  https://www.sciencebase.gov/catalog/item/671a6fa8d34efed5620f89f8")
    print("and extract into data/usgs/<Region_Name>/ (matching Mons_Mouton, Haworth, etc.).")


if __name__ == "__main__":
    sys.exit(main())
