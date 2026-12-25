"""COSMOS F814W<23.5 postage stamps joined to Cassata et al. morphologies."""

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.cosmology import Planck13
from astropy.io import fits
from astropy.table import Table, hstack, join

from . import paths

#: Cassata column -> name used throughout this project.
CASSATA_COLUMNS = {
    "ID": "CASSATA_ID",
    "MAG_AUTO_ACS": "MAG_AUTO_ACS",
    "R_PETRO": "RPETRO",
    "R_HALF": "RHALF",
    "CONC_PETRO": "CONCPETRO",
    "ASYMMETRY": "ASYMMETRY",
    "GINI": "GINI",
    "M20": "M20",
    "Axial Ratio": "Axial_Ratio",
    "AUTOCLASS": "AUTOCLASS",
    "CLASSWEIGHT": "CLASSWEIGHT",
}


def read_stamp_catalog(folder=None):
    """Read the GalSim COSMOS catalog: image locations, photo-z and fits.

    Adds ``ROW`` (row index in the original file, which is what paltas calls
    ``catalog_i``) and the stamp dimensions ``size_x``/``size_y``.
    """
    folder = paths.STAMPS if folder is None else folder
    main = Table.read(paths.require(folder / "real_galaxy_catalog_23.5.fits"))
    main["ROW"] = np.arange(len(main))
    fit = Table.read(paths.require(folder / "real_galaxy_catalog_23.5_fits.fits"))
    keep = ["IDENT", "mag_auto", "flux_radius", "zphot", "sersicfit", "viable_sersic"]
    stamps = join(main, fit[keep], keys="IDENT")
    stamps.rename_column("zphot", "photoz")

    # Written by paltas the first time it opens the sample; same row order.
    cache = np.load(paths.require(folder / "paltas_catalog.npy"), mmap_mode="r")
    if not np.array_equal(cache["IDENT"], np.asarray(main["IDENT"])):
        raise ValueError("paltas_catalog.npy does not match real_galaxy_catalog_23.5.fits")
    for name in ("size_x", "size_y"):
        stamps[name] = np.asarray(cache[name])[stamps["ROW"]]
    return stamps


def read_cassata(path=None):
    """Read the Cassata et al. (2007) ACS morphology table (IRSA, v1.1)."""
    path = paths.CASSATA if path is None else path
    table = Table.read(paths.require(path), format="ascii.ipac")
    table.meta.clear()
    for name in ("R_PETRO", "R_HALF"):
        table[name].unit = u.pix  # the file says "pixels", which FITS rejects
    return table


def crossmatch(left, right, max_sep=1 * u.arcsec, unique=True):
    """Nearest neighbour in ``right`` for each ``left`` source.

    Both tables need ``RA`` and ``DEC`` in degrees. With ``unique`` each right
    source is used at most once, by its closest left source.

    Returns
    -------
    left_index, right_index : numpy.ndarray
    separation : astropy.units.Quantity
        Separations in arcsec.
    """
    def coords(table):
        return SkyCoord(np.asarray(table["RA"], float), np.asarray(table["DEC"], float), unit="deg")

    index, sep, _ = coords(left).match_to_catalog_sky(coords(right))
    keep = np.flatnonzero(sep < max_sep)
    if unique:
        keep = keep[np.argsort(sep[keep], kind="stable")]
        keep = np.sort(keep[np.unique(index[keep], return_index=True)[1]])
    return keep, index[keep], sep[keep].to(u.arcsec)


def physical_size(pixels, pixel_scale, z, cosmology=Planck13):
    """Proper size in Mpc of an angular size in pixels (arcsec/pixel scale)."""
    angle = np.asarray(pixels) * np.asarray(pixel_scale) * u.arcsec
    distance = cosmology.angular_diameter_distance(np.asarray(z, float))
    return (angle.to_value(u.rad) * distance).to_value(u.Mpc)


def absolute_magnitude(mag, z, cosmology=Planck13):
    """Absolute magnitude from the distance modulus, without K-correction."""
    return np.asarray(mag) - cosmology.distmod(np.asarray(z, float)).value


def build_morphology_catalog(stamps=None, cassata=None, cosmology=Planck13):
    """Stamps matched to Cassata morphology within 1 arcsec, sorted by IDENT.

    Adds ``MATCH_SEP`` (arcsec), ``MAG_DIFF`` (stamp minus Cassata, not cut
    on), ``RPETROreal``/``RHALFreal`` (proper Mpc) and ``MAGabs``.
    """
    stamps = read_stamp_catalog() if stamps is None else stamps
    cassata = read_cassata() if cassata is None else cassata
    i, j, sep = crossmatch(stamps, cassata)
    morphology = cassata[list(CASSATA_COLUMNS)][j]
    morphology.rename_columns(list(CASSATA_COLUMNS), list(CASSATA_COLUMNS.values()))
    merged = hstack([stamps[i], morphology], join_type="exact")
    merged["MATCH_SEP"] = sep.value
    merged["MAG_DIFF"] = merged["MAG"] - merged["MAG_AUTO_ACS"]
    for name in ("RPETRO", "RHALF"):
        merged[name + "real"] = physical_size(
            merged[name], merged["PIXEL_SCALE"], merged["photoz"], cosmology
        )
    merged["MAGabs"] = absolute_magnitude(merged["MAG"], merged["photoz"], cosmology)
    merged.sort("IDENT")
    return merged


def iter_stamps(catalog, folder=None, use_cache=True):
    """Yield ``(k, image)`` for every row ``k`` of ``catalog``.

    Images come from the per-galaxy cache paltas writes (``npy_files``) if it
    exists, which is far faster, and otherwise from the original FITS files.
    FITS rows are grouped by file, **not** in catalog order, because each file
    holds about 1000 extensions and is slow to open. Always store or label the
    image using the yielded ``k``.
    """
    folder = paths.STAMPS if folder is None else folder
    cache = folder / "npy_files"
    if use_cache and cache.is_dir():
        for k, row in enumerate(catalog["ROW"]):
            yield k, np.load(cache / f"img_{row}.npy").astype(np.float32)
        return
    names = np.char.strip(np.asarray(catalog["GAL_FILENAME"]).astype(str))
    hdu = np.asarray(catalog["GAL_HDU"], dtype=int)
    for name in np.unique(names):
        rows = np.flatnonzero(names == name)
        with fits.open(paths.require(folder / name), memmap=False) as hdus:
            for k in rows[np.argsort(hdu[rows], kind="stable")]:
                yield int(k), np.array(hdus[hdu[k]].data, dtype=np.float32)
