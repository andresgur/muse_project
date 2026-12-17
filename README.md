# muse_project

These scripts were developed for [Gúrpide et al. 2022](https://ui.adsabs.harvard.edu/abs/2022A%26A...666A.100G/abstract) and have been regularly updated since then. They allow to extract useful information mainly from MUSE datacubes and images but there's also some functionality to extract fluxes from hst images and chandra PSF profiles. Scripts can be run from the command line. Run `python <script> -h ` to check the input variables and a small description of the script.

## CHANDRA (not up to date)
marxsim_script.py --> Script to be run from the command line to simulate N PSFs based on a given chandra observation. Ciao and marx need to be properly setup before running the script. 

check_extension.py --> Script to be run after marxsim_script.py has been run to analyse the output. Use python marxsim_script.py -h to obtain the available command line arguments

## HST
aperture_photometry.py --> Script to retrieve magnitudes, fluxes from a given ds9 region (it automatically reads the necessary keywords from the header to perform the corrections). A finite aperture correction is needed for small PSFs. Background subtraction is also possible (must be added a second line in the ds9 region file).

astro_corr.py --> Script to refine the astrometry of several HST images (more than one is possible, and the solution will be global to all of them) using the gaia catalogue. It uses [tweakreg(https://drizzlepac.readthedocs.io/en/latest/tweakreg.html)

## MUSE

### Line ratios
lineratio.py --> Script to perform the radio between two line flux maps

```
python lineratio.py -n NUMERATORS [NUMERATORS ...] [-en ENUMERATORS [ENUMERATORS ...]] -d DENOMINATOR [DENOMINATOR ...] [-ed EDENOMINATOR [EDENOMINATOR ...]] [-o [OUTDIR]] [-f [FILE]
```
Where numeratos and denominators are a space-separed list of fits files. The files with an "e" prefix are the uncertainty maps. -o and -f control the output dir and file naming.

### Reddening
deredden.py --> Script to deredden flux line maps, it needs as input the balmer decrement map (Halpha/Hbeta) and it will automatically localize the flux maps

deredden_momcheva.py --> Script to deredden flux line maps (based on e.g. [Momcheva et al. 2013](https://iopscience.iop.org/article/10.1088/0004-6256/145/2/47) see the Appendix), it needs as input the hbeta and halpha directories and it will automatically look for the line flux maps and deredden them.
```
python deredden_momcheva.py -a halpha_path -b hbeta_path -Rv 4.05 -i 2.86). It creates a map of E(B-V) and one with the uncertainty on E(B-V)
```
Correct cube from Galactic extinction (both Rv and EBV are optional. If not given EBV is taken from the [Schlafly & Finkbeiner 2011](https://ui.adsabs.harvard.edu/abs/2011ApJ...737..103S/abstract) EBV map using the cube coordinates.
```
python deredden_cube.py cube  -R Rv --ebv_gal EBV EBV_err
```
Derededen a spectrum (corrects for foreground extinction using the [Cardelli et al. 1998](https://scixplorer.org/abs/1989ApJ...345..245C/abstract) extinction curve (with $R_V = 3.1$) based on Ha and Hb and the input theoretical Balmer decrement, and then corrects for extragalactic extinction using the [Calzetti et al. 2000](https://scixplorer.org/abs/2000ApJ...533..682C/abstract) extinction law (with $R_V$ = 4.0 by default).
```
python derreden_spectrum.py <spectrum.fits> --Rv 4.0 -s 1 -z 0.00176 -i 2.86 --EBV_gal 0.05 0.01
```
### Utils

Extract a spectrum from a list of cubes from a ds9 region file. Different modes are possibles: sum, sums up the fluxes, mean, takes the mean over the region, psf uses an optimal extraction algorithm (still experimental) and individual will extract a spectrum from each pixel in the region. For the 'sum' mode, a correction for the finite aperture can be provided with the --e_fraction (<=1) (note only relevant for the 'sum' mode).
```
python extract_spectrum.py <cubefiles> -r/--region <region.reg> -b/--background <background.reg> -o/--outdir <outdir> --psf <optional, fits file containing the wavelength dependent PSF> -e/--e_fraction 1 -m/--mode [sum, mean, psf, individual] --ext 2
```
Get the peak position and FWHM of a given ds9 region or entire image
```
python get_image_peak.py <image> -r ds9regionfile.reg --psf [gaussian, moffat] --ext 1 --circular
```
Cut images from an input region ds9 file.
```
python cutfromregion.py <image or cube .fits? -r <ds9 region for the cut> -o <outname> (otherwise autonamed as cut+image)
```

Before             |  After
:-------------------------:|:-------------------------:
![Sectors profile](images/image_reg.png)  |  ![Radial profile](images/image_reg_cut.png)

image_stats.py --> Retrieve statistical information (min, max, mean) of a region or entire image by default
image_stats.py image.fits -region ds9reigonfile.reg

extract_radial_profiles.py images -n number_rectangles -r max_r (pixels) --offset <angle in deg> -w <width of the rectangles in pixels>

e.g. python extract_radial_profiles.py images -n 4 -r 70 --offset 10
Extraction regions             |  Radial averaged profiles
:-------------------------:|:-------------------------:
![Extraction regions](images/OIII5007_HBETAratio_n_4_max_70.png)  |  ![Radial profile](images/OIII5007_HBETAratio_profile_4.png)


### Coordinate adjustment
adjust_coordinates.py --> Runs a cross-correlation between an input reference image and the cube and estimates the offset needed to adjust the cube coordinates to the reference image (uses mpdaf [estimate_coordinate_offset](https://mpdaf.readthedocs.io/en/stable/api/mpdaf.obj.Image.html#mpdaf.obj.Image.estimate_coordinate_offset) and [adjust_coordinates](https://mpdaf.readthedocs.io/en/stable/api/mpdaf.obj.Image.html#mpdaf.obj.Image.adjust_coordinates)). The error after the adjusted is computed by looking at the centroids of stars common to both images after the correction. You can select how many of the brightest stars you want to use as well as the search radius (typically 0.5 arcminues i.e. ~MUSE FOV in WFM)
```
python adjust_coordinates.py cube.fits --hst <ref image, typically HST> -n/--nbright 5 -r/--radius 0.5 -c/-catalog gaia --create 
```
### Diagnostics

H2diags.py --> Computes metallicity maps based on Pilyugin, L. S., & Grebel, E. K. 2016, MNRAS, 457, 3678. 
A config file is needed and optionally a BPT file to exclude non-H2 regions (currently defined as having an index >1). Otherwise the whole map is used
python H2diags.py --config metal_config.py -bpt lineratios/bpt_diagrams_v2/BPT_2.fits or simply python H2diags.py --config metal_config.py 

Calculate the electron density from an input SII 6713/6731 ratio map (fits file) and either a fix temperature or a a SIII6132/SIII9069 ratio map (fits file as well) (note the extinction correction matters for this pair)
```
electron_density.py <SII6716_SII6731_ratio.fits> --temperature 10000 or SII6312_SII9069_ratio --ext 1 --outdir <outdir>
```

![Extraction regions](images/git_electron_density_tem_map.png) 



cleanskyres.py --> Uses [ZAP](https://academic.oup.com/mnras/article/458/3/3210/2589286) to remove sky features. Make sure to mask your sources before hand! (with the -r option you can pass a ds9 with several regions to be masked, ideally you wan to mask bright and extended sources)
### MAPPINGS

read_mappings.py --> Script to obtain predicted line ratios from the mapping libraries (python read_mappings.py <files> (for instance V_*_b0_001_s_lines.txt V_*b1_s_lines.txt [MVQP]_*b[0e]_s_lines.txt [MVQ]_*b10_s_lines.txt T_*b0_001_s_lines.txt T_*b1_s_* T_*b10_s_lines.txt). The script will read the paths to the BPT diagrams from bpt_config.py file

read_mappingsV.py --> Script to obtain predicted line ratios from the mapping V libraries. The script will read the paths to the BPT diagrams from bpt_config.py file

### BPT Diagram
bpt_colored.py -> Classifies each pixel based on the IFU-improved BPT diagrams from Law+2021. Outputs fits and pngs of BPT diagrams, colored for better visualization

python bpt_colored.py --config config_file (see an example in config_files)

![](images/grid_bpts.png)  |  ![](images/grid_img_bpt.png)

# Acknowledging

If these scripts were useful to you, we would greatly appreciate if you could cite the original paper for which these scripts were developed.
       
```
@article{2022A&A...666A.100G,
       author = {{G{\'u}rpide}, A. and {Parra}, M. and {Godet}, O. and {Contini}, T. and {Olive}, J. -F.},
        title = "{MUSE spectroscopy of the ULX NGC 1313 X-1: A shock-ionised bubble, an X-ray photoionised nebula, and two supernova remnants}",
      journal = {\aap},
     keywords = {instrumentation: spectrographs, stars: black holes, ISM: jets and outflows, stars: neutron, X-rays: binaries, accretion, accretion disks, Astrophysics - High Energy Astrophysical Phenomena},
         year = 2022,
        month = oct,
       volume = {666},
          eid = {A100},
        pages = {A100},
          doi = {10.1051/0004-6361/202142229},
archivePrefix = {arXiv},
       eprint = {2201.09333},
 primaryClass = {astro-ph.HE},
       adsurl = {https://ui.adsabs.harvard.edu/abs/2022A&A...666A.100G},
      adsnote = {Provided by the SAO/NASA Astrophysics Data System}
}
```

