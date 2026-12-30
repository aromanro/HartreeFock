"""Reproduce the measured water-vapor bend on a 1 cm^-1 grid. See measurement.md."""
import argparse
import hashlib
import io
from pathlib import Path
import time
import urllib.error
import urllib.request
import zipfile
import zlib

import numpy as np


URL = 'https://zenodo.org/records/14756766/files/H2O_measurements_700-2000cm-1.zip?download=1'
STEM = '4_FTS_H2O_trans_294.2_3.013_14.5677'
FIRST, END = 29904695, 40466049  # only the two local ZIP records of measurement 4
PART_SHA = '86df1e9add4aecc725bb150462a2f91dcd07127e4cf26184257c3742970d0001'
DATA_SHA = '6c5892f3d87c493d11a9b1615df5efa119e7ba4298f2b60fd062104963ffbb69'
INFO_SHA = '2e051a32f05f78dbaaf07ef40761a0a5f9314531b38b234ef532f7e74e3e46ad'


def download():
    request = urllib.request.Request(URL, headers={'Range': f'bytes={FIRST}-{END-1}'})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(request, timeout=90) as response:
                if response.status == 200:  # server ignored the range
                    response.read(FIRST)
                return response.read(END - FIRST)
        except urllib.error.HTTPError as error:
            if error.code != 429 or attempt == 2:
                raise
            time.sleep(10 * (attempt + 1))


def measurement(directory, archive=None):
    if archive:
        with zipfile.ZipFile(archive) as z:
            raw, info = z.read(STEM + '.asc'), z.read(STEM + '_info.dat')
    else:
        cache = directory / 'measurement4.zip.part'
        part = cache.read_bytes() if cache.exists() else download()
        if hashlib.sha256(part).hexdigest() != PART_SHA:
            raise ValueError('Unexpected ZIP range. Supply the original Zenodo ZIP with --archive.')
        if not cache.exists():
            cache.write_bytes(part)
        # This exact, checksum-verified fragment has no central directory.
        # Both entries use raw DEFLATE, 30-byte local headers and no extra fields.
        second = 40465814 - FIRST
        raw = zlib.decompress(part[30 + len(STEM + '.asc'):second], -15)
        info = zlib.decompress(part[second + 30 + len(STEM + '_info.dat'):], -15)
    if hashlib.sha256(raw).hexdigest() != DATA_SHA or hashlib.sha256(info).hexdigest() != INFO_SHA:
        raise ValueError('Expected the original measurement 4 spectrum and cell conditions')
    (directory / (STEM + '_info.dat')).write_bytes(info)
    return np.loadtxt(io.BytesIO(raw), unpack=True)


def smooth(x, transmission):
    """Gaussian FWHM 8 cm^-1 applied to transmission on the original fine grid."""
    centers = np.arange(1200, 2001)
    radius = 24.0
    if (x[0] > centers[0] - radius or x[-1] < centers[-1] + radius
            or not np.all(np.diff(x) > 0) or not np.isfinite(transmission).all()):
        raise ValueError('Incomplete, non-monotone or invalid transmission spectrum')
    out = np.empty(len(centers))
    for i, center in enumerate(centers):
        lo, hi = np.searchsorted(x, [center - radius, center + radius])
        nu = x[lo:hi]
        # Composite trapezoidal weights allow for the nonuniform last digits of x.
        w = np.gradient(nu)
        w[[0, -1]] *= .5
        w *= np.exp(-4 * np.log(2) * ((nu - center) / 8)**2)
        out[i] = (w * transmission[lo:hi]).sum() / w.sum()
    return centers, out


def nist_stretch(path):
    """Read the plain NIST/EPA water JCAMP file. Preserve its absorbance scale."""
    meta, samples = {}, []
    for line in path.read_text(encoding='latin-1').splitlines():
        if line.startswith('##'):
            key, value = line[2:].split('=', 1)
            meta[key] = value.strip()
        elif 'XYDATA' in meta and line.strip():
            start, *values = map(float, line.split())
            samples.extend((start + i * float(meta['DELTAX']), y * float(meta['YFACTOR']))
                           for i, y in enumerate(values))
    if (meta['CAS REGISTRY NO'] != '7732-18-5' or meta['STATE'] != 'gas'
            or meta['YUNITS'] != 'ABSORBANCE' or meta['XUNITS'] != '1/CM'
            or float(meta['XFACTOR']) != 1 or [x for x, _ in samples] != list(range(450, 3967, 4))):
        raise ValueError('Expected the 880-point NIST/EPA gas-phase water spectrum')
    return [(x, y) for x, y in samples if x >= 3200]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--archive', type=Path, help='Use a local copy of the complete Zenodo ZIP')
    parser.add_argument('--nist', type=Path, help='Also extract the stretch from a NIST water JCAMP')
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    grid, T = smooth(*measurement(args.directory, args.archive))
    np.savetxt(args.directory / 'bend.csv', np.column_stack((grid, T)), delimiter=',',
               header='cm_inv,T', comments='', fmt=['%d', '%.12g'])
    if args.nist:
        np.savetxt(args.directory / 'stretch.csv', nist_stretch(args.nist), delimiter=',',
                   header='cm_inv,absorbance', comments='', fmt=['%d', '%.12g'])
