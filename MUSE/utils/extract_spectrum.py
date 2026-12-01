# @Author: Andrés Gúrpide <agurpide>
# @Date:   02-09-2019
# @Email:  agurpidelash@irap.omp.eu
# @Last modified by:   agurpide
# @Last modified time: 28-03-2022
# Script to extract a spectrum from a certain region around a center of the cube. Background subtraction is also possible taking into acocunt the scaling of the areas

# imports
from mpdaf.obj import Cube, Image
from mpdaf.sdetect import compute_optimal_spectrum
import argparse
import os
import sys
from shutil import copy
import matplotlib.pyplot as plt
import muse_utils as mu
import logging
import mpdaf.MUSE.PSF as psf
import numpy as np
from regions import Regions


def energy_fraction(value):
    """Return a float constrained to the inclusive range from 0 to 1."""
    try:
        value = float(value)
    except (TypeError, ValueError):
        raise argparse.ArgumentTypeError("e_fraction must be a number between 0 and 1") from None

    if not 0.0 <= value <= 1.0:
        raise argparse.ArgumentTypeError("e_fraction must be between 0 and 1")
    return value


def add_extraction_metadata(output, region_file, background_file, extraction_mode, e_fraction):
    """Add the extraction provenance to an output FITS primary header."""
    header = output.primary_header
    header["REGION"] = (os.path.basename(region_file), "Source region file")
    header["E_FRACTION"] = (e_fraction, "Enclosed energy fraction")
    header["MODE"] = (extraction_mode, "Spectrum extraction mode")

    if background_file is not None:
        header["BACKGROUND"] = (os.path.basename(background_file), "Background region file")
    elif "BACKGROUND" in header:
        del header["BACKGROUND"]


def extract_spectrum(cube, reg_file, extraction_mode="sum"):
    """Extract spectrum from a cube given a region (from read_ds9) and a mode.

    Parameters
    ----------
    cube: mpdaf.obj.Cube
        Cube to extract the spectrum from
    reg: str
        Region file
    extraction_mode: str
        Mode can be sum for integrated spectrum, mean, psf, or individual for
        spectra with at least one unmasked wavelength

    Returns
    -------
    spe: mpdaf.obj.Spectrum or list of mpdaf.obj.Spectrum
        Extracted spectrum(s) from the cube
    
    """
    try:
        reg = Regions.read(reg_file, format="ds9")[0]

        centerra = reg.center.fk5.ra
        centerdec = reg.center.fk5.dec

        region_type = type(reg).__name__

        if region_type == 'CircleSkyRegion':
            radius = reg.radius
            try:
                cube.mask_region((centerdec.value, centerra.value), radius.value,
                                                          inside=False, unit_center=centerra.unit,
                                                          unit_radius=radius.unit, unit_wave=cube.wave.unit)
                logger.info("Extracting spectrum from cube %s around position (%s) for region %s" % (cubefile,
                            (centerra, centerdec), region_type))
            except Exception:
                logger.error("Exception occurred", exc_info=True)
                return None, None

        elif region_type == 'EllipseSkyRegion':
            # fucking ds9 internally multiplies by two the radii of the ellipse to obtain width and height (!) so we divide by a factor 2 cause mpdaf wants radii
            width = reg.width
            height = reg.height
            angle = reg.angle

            cube.mask_ellipse((centerdec.value, centerra.value), (width.value / 2, height.value / 2), angle.value, inside=False,
                                 lmin=None, lmax=None, unit_center=centerra.unit, unit_radius=height.unit)
            logger.info("Extracting spectrum from cube %s around position (%s) for region %s" % (cubefile,
                        (centerra, centerdec), region_type))
        elif region_type == 'CircleAnnulusSkyRegion':
            inner_radius = reg.inner_radius
            outer_radius = reg.outer_radius
            cube.mask_region((centerdec.value, centerra.value), inner_radius.value, inside=True,
                                 lmin=None, lmax=None, unit_center=centerra.unit, unit_radius=inner_radius.unit)
            cube.mask_region((centerdec.value, centerra.value), outer_radius.value, inside=False,
                                 lmin=None, lmax=None, unit_center=centerra.unit, unit_radius=inner_radius.unit)
            logger.info("Extracting spectrum from cube %s around position (%s) for region %s" % (cubefile,
                        (centerra, centerdec), region_type))
        elif region_type == "RectangleSkyRegion":
            half_width = reg.width / 2
            half_height = reg.height / 2
            angle = reg.angle.to("degree").value # in degrees
            cube.mask_region((centerdec.value, centerra.value), (half_width.value, half_height.value),
                                                      inside=False, unit_center=centerra.unit,
                                                      unit_radius=half_width.unit, unit_wave=cube.wave.unit, posangle=angle)
        else:
            raise ValueError("Region type %s not implemented(!)" % region_type)
    except ValueError as e:
        print(e)
        logger.warning("Region %s not implemented yet. Will use a mask to approximate the region" % region_type)
        mask = mu.region_to_mask(cube[0, :, :], region_file)
        # mask every pixel of the cube with the mask
        extended_mask = np.tile(mask[:, :, np.newaxis], (1, 1, num_slices))
        #cube.mask[:, :, :] = mask
        cube.maks_selection(extended_mask)

    cube.crop()
    cube.info()

    if extraction_mode == 'sum':
        logger.info("Summing output spectra")
        spe = cube.sum(axis=(1, 2))
    elif extraction_mode == 'mean':
        logger.info("Averaging output spectra")
        spe = cube.mean(axis=(1, 2))

    elif extraction_mode == 'psf':
        if args.psf is None:
            logger.error("PSF mode requires a fits file PSF")
            sys.exit()
        else:

            white_light_image = cube.sum(axis=0)

            psf_table, header, headername = mu.read_psf_fits(args.psf, extension)

            if "Beta" in header:
                avg_beta = float(header['Beta'])
            else:
                avg_beta = None

            logger.info("Creating PSF cube...")
            psf_cube = psf.create_psf_cube(cube.shape, psf_table["FWHM"], avg_beta, cube.wcs)
            psf_moffat = Image(wcs=white_light_image.wcs, data=np.sum(psf_cube, axis=0), cmap='inferno', mask=white_light_image.mask)
            peak_center = psf_moffat.peak()
            energy_square_size_x, energy_square_size_y = psf_moffat.ee_size(center=(peak_center['y'], peak_center['x']), cont=0, frac=e_fraction)
            center_pix = psf_moffat.wcs.sky2pix((peak_center['y'], peak_center['x']))[0]
            radius = energy_square_size_x / 2
            logger.info("Extraction radius determining energy fraction of %.1f is %.1f arcsec" % (e_fraction, radius))
            figure_comparison, axes = plt.subplots(nrows=1, ncols=2, figsize=(16.0, 10.0), subplot_kw={'projection': white_light_image.wcs.wcs},
                                                   gridspec_kw={'wspace': 0, 'hspace': 0}, sharex=True)
            figure_comparison.suptitle(t=f"Extraction region for {reg_file}")
            moffat_ax = axes[1]

            # we need one region for each plot
            # X is the size of a square so its half of the radius
            ex_region_moffat = plt.Circle(center_pix, radius / white_light_image.get_step('arcsec')[0], color='b', fill=False)
            moffat_ax.add_artist(ex_region_moffat)
            moffat_ax.set_yticklabels([])
            moffat_ax.set_title("PSF")
            psf_moffat.plot(ax=moffat_ax)
            moffat_ax.set_yticklabels([])

            image_ax = axes[0]
            peak_wimage = white_light_image.peak()
            image_ax.set_title("Extraction region")
            image_ax.errorbar(peak_wimage["p"], peak_wimage["q"], lw=0, fmt='x', color='red')
            ex_region_image = plt.Circle(center_pix, radius / white_light_image.get_step('arcsec')[0], color='b', fill=False)
            image_ax.add_artist(ex_region_image)
            white_light_image.plot(ax=image_ax)
            #plt.show()
            logger.info("Cutting extraction region encircling %.1f %% of the energy..." % e_fraction)
            cube = cube.subcube_circle_aperture((peak_wimage['y'], peak_wimage['x']), radius, unit_center='deg', unit_radius='arcsec',
                                                      unit_wave=cube.wave.unit)
            cube.crop()
            # cut PSF again with new cube (maybe unnecessary but just so the mask and the cube sizes match)
            psf_cube = psf.create_psf_cube(cube.shape, psf_table["FWHM"], avg_beta, cube.wcs)

            logger.info("Extracting spectrum weighted by PSF")
            dummy_mask = np.ones((cube.shape[1], cube.shape[2]))  # dummy mask required by the method
            spe = compute_optimal_spectrum(cube, dummy_mask, psf_cube)
    elif extraction_mode == 'individual':
        from mpdaf.obj import iter_spe
        # get spectra from the cube, skipping masked pixels
        spe = [spectrum for spectrum in iter_spe(cube)
               if np.ma.count(spectrum.data) > 0]

        
    return spe, cube


def make_extraction_image(image, source_region, background_region=None, outdir="."):

    img_figure, ax = plt.subplots(1, subplot_kw={'projection': image.wcs.wcs})

    image.plot(ax=ax, scale='linear', colorbar="v", show_xlabel=True, show_ylabel=True, zscale=True)
    if source_region is not None:
        mu.plot_regions(source_region, ax, image.data_header)
    if background_region is not None:
        mu.plot_regions(background_region, ax, image.data_header)
    im = ax.images
    cb = im[-1].colorbar
    cb.ax.set_ylabel("Flux (%s)" % image.unit)

    ax.set_xlabel('Ra')
    ax.set_ylabel('Dec')
    img_figure.savefig("%s/extraction_regions.png" % outdir)
    plt.close()


# read arguments
ap = argparse.ArgumentParser(description='Parameters for spectrum extraction of a subcube region of the input cube')
ap.add_argument("input_files", nargs='+', help="List of fits muse data cubes to be loaded")
ap.add_argument("-r", "--region", nargs=1, help="Region file with the region to be extracted (only one). Output names are taken from the region", type=str)
ap.add_argument("-b", "--background", nargs="?", help="Background region", type=str, default=None)
ap.add_argument("-o", "--outdir", nargs='?', help="Name of the output directory", default="subcubes", type=str)
ap.add_argument("--psf", help='Fits file containing the FWHM as a function of wavelength', type=str, nargs='?', default=None)
ap.add_argument("-e", "--e_fraction", help='Energy fraction to be enclosed in the extraction region (only used in sum and psf modes). Must be between 0 and 1. Default 1.0. The spectrum fluxes are corrected for the finite aperture if e_fraction < 1.0', 
                type=energy_fraction, nargs='?', default=1.0)
ap.add_argument("-m", "--mode", choices=["sum", "mean", "psf", "individual"], default="sum", help="Default: sum")
ap.add_argument("--ext", help='Extension to read from the PSF fits file', type=int, nargs='?', default=2)

args = ap.parse_args()

muse_cubes = args.input_files
region_file = args.region[0]
outdir = args.outdir
extraction_mode = args.mode
outdir = args.outdir + "_" + extraction_mode
extension = args.ext

e_fraction = args.e_fraction

scriptname = os.path.basename(__file__)
# logger

logger = logging.getLogger(scriptname)
logger.setLevel(logging.DEBUG)
out_format = logging.Formatter('%(name)s - %(levelname)s - %(message)s')

# handler
stream_handler = logging.StreamHandler()
stream_handler.setLevel(logging.DEBUG)
stream_handler.setFormatter(out_format)
logger.addHandler(stream_handler)

figure_comparison = None
white_light_image = None

if not os.path.isfile(region_file):
    logger.error("Region file %s not found" % region_file)
    sys.exit()

if not os.path.isdir(outdir):
    os.mkdir(outdir)

for cubefile in muse_cubes:

    outname = 'subcube%s' % (os.path.basename(region_file).replace(".reg", ""))

    outcubename = os.path.basename(cubefile).replace(".fits", "")
    if os.path.isfile(cubefile):
        logger.debug('Loading cube %s ...' % cubefile)
        cube = Cube(cubefile)
        logger.debug('Loading successful')
        print(cube)

    else:
        logger.error("Cube %s not found. Skipping..." % cubefile)
        continue
    make_extraction_image(cube.sum(axis=0), region_file, args.background, outdir)
    source_spe, source_subcube = extract_spectrum(cube, region_file, extraction_mode)
    # create white light image
    if white_light_image is None:
        white_light_image = source_subcube.sum(axis=0)
        add_extraction_metadata(
            white_light_image, region_file, args.background, extraction_mode, e_fraction
        )
        white_light_image.write("%s/%s%s_img.fits" % (outdir, outcubename, outname))
        logger.info("Number of pixels used in the extraction region: %d" %np.ma.count(white_light_image.data))

        del(white_light_image) # free memory
    #source_subcube.write("%s/%s%s_subcube.fits" % (outdir, outcubename, outname))

    # background region is present, subtract it from the source spectrum
    if args.background is not None:
        if extraction_mode =='individual':
            background_extraction_mode = 'mean' # for individual extraction, we use mean background
        else:
            background_extraction_mode = extraction_mode
        
        back_spe, bkg_subcube = extract_spectrum(cube, args.background, background_extraction_mode)
        bkg_subcube_wl = bkg_subcube.sum(axis=0)
        add_extraction_metadata(
            bkg_subcube_wl, region_file, args.background, extraction_mode, e_fraction
        )
        bkg_subcube_wl.write("%s/%s%s_bkgimg.fits" % (outdir, outcubename, outname))
        # free memory
        del(bkg_subcube)
        del (bkg_subcube_wl)
        add_extraction_metadata(
            back_spe, region_file, args.background, extraction_mode, e_fraction
        )
        back_spe.write("%s/%s%s_bkgspec.fits" % (outdir, outcubename, outname))
        if extraction_mode == "sum" or extraction_mode=='mean':
            if extraction_mode=='sum':
                logger.info("Subtracting scaled background...")
                bkg_reg = Regions.read(args.background, format="ds9")[0]
                bkg_area = mu.region_to_aperture(bkg_reg, cube.wcs.wcs).area
                source_reg = Regions.read(region_file, format="ds9")[0]
                source_area = mu.region_to_aperture(source_reg, cube.wcs.wcs).area
                # rescale background by areas and apply EER        
                corrected_spe = (source_spe -  source_area / bkg_area * back_spe) / e_fraction
            elif extraction_mode =='mean':
            # no correction for finite aperture since we are interested in the mean, also the background is already scaled by area since we get the mean background
                corrected_spe = (source_spe -  back_spe)
            add_extraction_metadata(
                corrected_spe, region_file, args.background, extraction_mode, e_fraction
            )
            corrected_spe.write("%s/%s%s_source_subspec.fits" % (outdir, outcubename, outname))
            plt.figure()
            corrected_spe.info()
            corrected_spe.plot(title="Extracted spectrum for region %s, subtracted background from %s" % (region_file, args.background))
            plt.savefig("%s/%s%s_source_sub_spe.png" % ((outdir, outcubename, outname)))
        elif extraction_mode == 'individual':
            # no correction for e_fraction here since they are from individual pixels
            for i in range(len(source_spe)):
                corrected_spe = source_spe[i] - back_spe
                add_extraction_metadata(
                    corrected_spe, region_file, args.background, extraction_mode, e_fraction
                )
                corrected_spe.write("%s/%s%s_source_subspec_%d.fits" % (outdir, outcubename, outname, i))
        elif extraction_mode == 'psf':
            logger.info("PSF extraction mode with background not implemented yet.!!!")
    else:
        # case no background but still with aperture correction
        if extraction_mode=='sum' or extraction_mode=='psf':
            print(f"Correcting the spectrum by the finite aperture: {e_fraction * 100:.2f}%")
            source_spe /= e_fraction
        
    if source_spe is None and source_subcube is None:
        logger.error("Region not implemented yet, skipping cube %s" % cubefile)
        continue

    del source_subcube # free memory
    del cube # free memory

    if extraction_mode != "individual":
        plt.figure()
        source_spe.info()
        source_spe.plot(title="Extracted spectrum for region %s" % region_file)
        plt.savefig("%s/%s%s_source_spe.png" % ((outdir, outcubename, outname)))
        add_extraction_metadata(
            source_spe, region_file, args.background, extraction_mode, e_fraction
        )
        source_spe.primary_header["COMMENT"] = "Spectrum extracted from %s using mode: %s" % (region_file, args.mode)
        source_spe.write("%s/%s%s_sourcespec.fits" % (outdir, outcubename, outname))
    else:
        # let's plot individual spectra in a multipanel plot
        if not source_spe:
            logger.warning("No unmasked spectra in region %s for cube %s", region_file, cubefile)
            continue
        rows = 5
        cols = int(np.ceil(len(source_spe) / rows))
        fig, axes = plt.subplots(rows, cols, figsize=(15, 10), squeeze=False)
        # add a tile with the region to the WHOLE figure
        fig.suptitle("Region: %s" % region_file)

        for i in range(len(source_spe)):
            ax = axes[i // cols, i % cols]
            spectrum = source_spe[i]
            spectrum.plot(ax=ax)
            ax.text(0.5, 0.9, "Slice %d" % i, transform=ax.transAxes, ha="center")
            add_extraction_metadata(
                spectrum, region_file, args.background, extraction_mode, e_fraction
            )
            spectrum.primary_header["COMMENT"] = "Spectrum extracted from %s using mode: %s" % (region_file, args.mode)
            spectrum.write("%s/%s%s_sourcespec_%d.fits" % (outdir, outcubename, outname, i))
        plt.tight_layout()
        plt.savefig("%s/%s%s_source_spe.png" % (outdir, outcubename, outname))

    logger.debug('Writing outputs to %s...' % outdir)
 
    mu.plot_image("%s/%s%s_whiteimage" % (outdir, outcubename, outname), "%s/%s%s_img.fits" % (outdir, outcubename, outname))
    if args.background is not None:
        mu.plot_image("%s/%s%s_bkgimg" % (outdir, outcubename, outname), "%s/%s%s_bkgimg.fits" % (outdir, outcubename, outname))

    if figure_comparison is not None:
        figure_comparison.savefig("%s/%s%sextraction_region.pdf" % (outdir, outcubename, outname))

    # copy the region file to the output directory for reference
    copy(region_file, f"{outdir}/{os.path.basename(region_file)}")
