import sys
import argparse
import os
import numpy as np
import urllib.request
import logging
import glob
import shutil
from pathlib import Path
from astropy.io import fits
from astropy.wcs import WCS
from reproject.mosaicking import find_optimal_celestial_wcs
from reproject import reproject_interp
from reproject.mosaicking import reproject_and_coadd


def createParser():
    '''Create command line interface.'''
    # When --help or no args are given, print this help
    usage_text = (
        "Run python with this script:"
        "  python " + __file__ + "[options]"
    )

    parser = argparse.ArgumentParser(description=usage_text)

    parser.add_argument(
        "--data_release", default="dr3",
        choices=["dr2", "dr3"],
        help="Data release",
    )
    parser.add_argument(
        "--ra", default=180.0,
        type=float,
        help="Right Ascension in degrees",
    )
    parser.add_argument(
        "--dec", default=45.0,
        type=float,
        help="Declination in degrees",
    )
    parser.add_argument(
        "--fits_number", default=1,
        type=int,
        help="Number of FITS files to download",
    )
    parser.add_argument(
        "--fits_size", default=4096,
        type=int,
        help="Image size in the FITS file",
    )
    parser.add_argument(
        "--random", default=0,
        choices=[0, 1],
        type=int,
        help="Whether to download images with random coordinates (1) or with the specified RA and DEC (0)",
    )
    parser.add_argument(
        "--output_path", default="dataset",
        type=str,
        help="Output path for downloaded FITS files",
    )

    return parser


def download(data_release, ra, dec, fits_size, output_path):

    fov = image_to_fov(fits_size)

    url = f'https://lofar-surveys.org/{data_release}-cutout.fits?pos={ra}%20{dec}&size={fov}'

    if not os.path.exists(output_path):
        os.makedirs(output_path)

    ra = round(ra, 4)
    dec = round(dec, 4)

    file_Path = os.path.join(output_path, 'RA_{ra}_DEC_{dec}_size_{fits_size}.fits'.format(ra=ra, dec=dec, fits_size=fits_size))
    print(f"Downloading FITS file RA={ra}, DEC={dec} to {file_Path}...")
    try:
        urllib.request.urlretrieve(url, file_Path)
        print(f"Successfully downloaded {file_Path}")
        return 0, file_Path
    except Exception as e:
        print(f"FITS file RA={ra}, DEC={dec} doesn't exist...")
        return 1, None

def image_to_fov(image_size):
    fov = float(image_size / 40)
    return fov

def generate_random_coordinates():

    ra = np.random.uniform(0, 360)
    dec = np.random.uniform(-90, 90)
    return ra, dec

def get_mosaic_coords(nb_images, fov):
    mosaic_coords = []
    fov_deg = fov / 60
    ra0, dec0 = generate_random_coordinates()
    overlap = 0.7
    
    for k in range(nb_images):
        dec = dec0 - k * fov_deg * overlap
        dra = (fov_deg * overlap) / np.cos(np.deg2rad(dec))

        for n in range(nb_images):
            ra = (ra0 + n * dra) % 360
            mosaic_coords.extend([(ra, dec)])

    return mosaic_coords


def get_nb_images_per_mosaic(fits_size):
    overlap = 0.7
    fits_size = fits_size + int(fits_size * (1-overlap) * 2)
    print(f"Final FITS size: {fits_size}")
    nb_images = np.ceil(fits_size / 4000)
    return fits_size, int(nb_images)

def download_mosaic(data_release, fits_size, output_path):
    
    paths = []
    fits_size, nb_images = get_nb_images_per_mosaic(fits_size)
    mosaic_fits_size = int(fits_size / nb_images)
    mosaic_fov = image_to_fov(mosaic_fits_size)
    mosaic_coords = get_mosaic_coords(nb_images, mosaic_fov)
    print(f"Downloading {len(mosaic_coords)} FITS files for mosaic creation...")

    for ra, dec in mosaic_coords:
        status, file_Path = download(data_release, ra, dec, mosaic_fits_size, output_path)
        if status == 0:
            hdul = fits.open(file_Path)
            data = hdul[0].data
            if np.isnan(data).any():
                data[np.isnan(data)] = 0
                hdul.close()
                #status = 1
                #print(f"FITS file RA={ra}, DEC={dec} contains NaN values. Skipping this tile.")
                #break
                paths.append(file_Path)
            else:
                hdul.close()
                paths.append(file_Path)
        else:
            print(f"Failed to download FITS file for RA={ra}, DEC={dec}. Skipping this tile.")
            break
    return status, paths

def make_mosaic(pointing_pattern, fits_size, logger=None):

    print("Creating mosaic...")

    label = f"{os.path.basename(pointing_pattern[0]).split('_size')[0]}_size_{fits_size}_mosaic_raw"

    # --- Fix WCS ---
    tmp_files = []
    hdus = []

    for fits_name in pointing_pattern:
        tmp_path = fix_wcs(fits_name, logger)
        if tmp_path:
            tmp_files.append(tmp_path)
            try:
                hdus.append(fits.open(tmp_path))
            except Exception as e:
                logger.error(f"Error opening fixed file {tmp_path}: {e}")

    try:
        # --- WCS global optimisé ---
        wcs_out, shape_out = find_optimal_celestial_wcs(hdus)
        #shape_out = (fits_size, fits_size)

        base_header = wcs_out.to_header()

        # Copier header utile
        source_header = hdus[0][0].header
        exclude_prefixes = ('DATE', 'date')
        exclude_keys = {'BMAJ', 'BMIN', 'BPA', 'DATE-OBS', 'DATE-END', 'TIMESYS'}

        for key, value in source_header.items():
            if key in exclude_keys or key.startswith(exclude_prefixes):
                continue
            if key not in base_header:
                base_header[key] = value

        base_header['LABEL'] = label

        # --- Reprojection + coadd ---
        array, footprint = reproject_and_coadd(
            hdus,
            wcs_out,
            shape_out=shape_out,
            reproject_function=reproject_interp
        )

        # --- Beam mean ---
        bmaj = np.mean([h[0].header.get('BMAJ', np.nan) for h in hdus])
        bmin = np.mean([h[0].header.get('BMIN', np.nan) for h in hdus])
        bpa  = np.mean([h[0].header.get('BPA',  np.nan) for h in hdus])

        if np.isfinite(bmaj): base_header['BMAJ'] = bmaj
        if np.isfinite(bmin): base_header['BMIN'] = bmin
        if np.isfinite(bpa):  base_header['BPA']  = bpa

        # --- Output ---
        hdu_out = fits.PrimaryHDU(array, header=base_header)

        filename_out = f"{label}.fits"
        output_path = os.path.join(os.path.dirname(pointing_pattern[0]), filename_out)

        hdu_out.writeto(output_path, overwrite=True)
        print(f"Mosaic created: {output_path}")

        # Compat pybdsf
        # with fits.open(output_path, mode='update') as hdul:
        #     header = hdul[0].header
        #     if 'RESTFRQ' in header and 'RESTFREQ' not in header:
        #         header['RESTFREQ'] = header['RESTFRQ']
        #         logger.debug("Added RESTFREQ for PyBDSF compatibility")
        #     hdul.flush()

        return output_path

    except Exception as e:
        logger.error(f"Error creating mosaic: {e}", exc_info=True)
        return None

    finally:
        for hdu in hdus:
            hdu.close()

def resize_mosaic(mosaic_path, fits_size, logger=None):
    print(f"Resizing mosaic {mosaic_path} to {fits_size}x{fits_size}...")
    try:
        with fits.open(mosaic_path) as hdul:
            data = hdul[0].data
            header = hdul[0].header

            # Resize data
            data_shape = data.shape
            diff_x = data_shape[1] - fits_size
            diff_y = data_shape[0] - fits_size
            new_data = data[diff_x//2:data_shape[1]-(diff_x - diff_x//2), diff_y//2:data_shape[0]-(diff_y - diff_y//2)]
            if np.isnan(new_data).any():
                new_data[np.isnan(new_data)] = 0
            print(f"Original data shape: {data_shape}, Resized data shape: {new_data.shape}")

            # Update header for new size
            header['NAXIS1'] = fits_size
            header['NAXIS2'] = fits_size

            # Write resized mosaic to new file
            resized_path = mosaic_path.replace('_mosaic_raw.fits', f'.fits')
            fits.PrimaryHDU(new_data, header=header).writeto(resized_path, overwrite=True)
            print(f"Resized mosaic saved to {resized_path}")
            return resized_path

    except Exception as e:
        logger.error(f"Error resizing mosaic: {e}", exc_info=True)
        return None

def cleanup_tmp_files(pattern, keep_originals=True, logger=None):
    """Clean up temporary files and optionally original pointings.
    Parameters
    ----------
    pattern : str
        Glob pattern for files to clean
    keep_originals : bool
        If False, remove original pointings; if True, move them to subdirectory
    logger : logging.Logger
        Logger instance
    """
    if logger is None:
        logger = logging.getLogger("mosaic_creator")

    # Remove temporary files
    tmp_files = list(pattern)
    print(f"Cleaning up temporary files")
    for f in tmp_files:
        try:
            f = f"{f}_tmp"
            if os.path.exists(f):
                os.remove(f)
            logger.debug(f"Removed temporary file: {f}")
        except Exception as e:
            logger.error(f"Error removing temporary file {f}: {e}")

    if not keep_originals:
        # Remove original pointing files
        original_files = glob.glob(pattern)
        for f in original_files:
            try:
                if os.path.exists(f):
                    os.remove(f)
                logger.debug(f"Removed original pointing file: {f}")
            except Exception as e:
                logger.error(f"Error removing original file {f}: {e}")

def fix_wcs(fits_path, logger=None):
    """Fix WCS headers in FITS file to ensure 2D celestial projection.
    Parameters
    ----------
    fits_path : str or Path
        Path to the FITS file to fix
    logger : logging.Logger
        Logger instance
    Returns
    -------
    Path
        Path to the fixed temporary file, or None if failed
    """
    if logger is None:
        logger = logging.getLogger("mosaic_creator")

    fits_path = Path(fits_path)
    tmp_path = fits_path.with_name(f"{fits_path.name}_tmp")

    try:
        with fits.open(fits_path) as hdul:
            orig_hdu = hdul[0]
            # Extract the 2D image data
            data = orig_hdu.data

            if data is None:
                raise ValueError("No data in FITS file")

            # Reduce to 2D safely
            if data.ndim == 2:
                new_data = data
            elif data.ndim == 3:
                new_data = data[0]
            elif data.ndim >= 4:
                new_data = data[0, 0]
            else:
                raise ValueError(f"Unsupported data dimensions: {data.shape}")
            # Compute the celestial WCS (2D)
            celestial_wcs = WCS(orig_hdu.header).celestial
            # Create a new header from the 2D WCS
            new_header = celestial_wcs.to_header()

            # Copy additional non-WCS header entries from the original
            for key, value in orig_hdu.header.items():
                # Skip keys related to multi-dimensional axes
                if key.startswith(('NAXIS', 'CRPIX', 'CRVAL', 'CDELT', 'CTYPE', 'CUNIT', 'PC', 'CD')):
                    continue
                if key not in new_header:
                    new_header[key] = value

            # Force header to 2D
            new_header['NAXIS'] = 2
            for axis in (3, 4):
                for prefix in ('NAXIS', 'CRPIX', 'CRVAL', 'CDELT', 'CTYPE', 'CUNIT'):
                    new_header.pop(f'{prefix}{axis}', None)
        # Write the temporary file with trimmed data and cleaned header
        hdu_tmp = fits.PrimaryHDU(data=new_data, header=new_header)
        hdu_tmp.writeto(tmp_path, overwrite=True)
        logger.debug(f"Fixed WCS for {fits_path}")
        return tmp_path

    except Exception as e:
        logger.error(f"Error fixing WCS for {fits_path}: {e}", exc_info=True)
        return None
        
def run_mosaic(args):

    fits_number = args.fits_number
    k = 0
    while k < fits_number:
        status, mosaic_paths = download_mosaic(args.data_release, args.fits_size, args.output_path)
        k += 1
        if status != 0:
            print("...............................................................................")
            fits_number += 1
            continue
    path = make_mosaic(mosaic_paths, args.fits_size)
    resize_mosaic(path, args.fits_size)
    cleanup_tmp_files(mosaic_paths, keep_originals=True)

def main():
    argv = sys.argv

    parser = createParser()
    args = parser.parse_args(argv[1:])

    run_mosaic(args)

if __name__ == "__main__":

    err = 1
    try:
        err = main()
    except Exception as e:
        print("\n" + str(e))
        sys.exit(err)
    sys.exit(err)
