import sys
import argparse
import os
import numpy as np
import urllib.request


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

def run(args):

    if args.random == 1:
        fits_number = args.fits_number
        k = 0
        pos = []
        while k < fits_number:
            ra, dec = generate_random_coordinates()
            if round(ra, 4) in [round(p[0], 4) for p in pos] and round(dec, 4) in [round(p[1], 4) for p in pos]:
                print("Coordinates already used, generating new random coordinates...")
                fits_number += 1
                continue
            pos.append((ra, dec))
            status, _ = download(args.data_release, ra, dec, args.fits_size, output_path=args.output_path)

            if status != 0:
                print("Downloading another FITS file with random coordinates...")
                print("...............................................................................")
                fits_number += 1
            k += 1
    else:
        ra, dec = args.ra, args.dec
        if ra < 0 or ra >= 360:
            raise ValueError("RA must be in the range [0, 360)")
        if dec < -90 or dec > 90:
            raise ValueError("DEC must be in the range [-90, 90]")
        status = download(args.data_release, ra, dec, args.fits_size, output_path=args.output_path)
        if status != 0:
            raise ValueError(f"FITS file RA={ra}, DEC={dec} doesn't exist.")


def main():
    argv = sys.argv

    parser = createParser()
    args = parser.parse_args(argv[1:])

    run(args)

if __name__ == "__main__":

    err = 1
    try:
        err = main()
    except Exception as e:
        print("\n" + str(e))
        sys.exit(err)
    sys.exit(err)
