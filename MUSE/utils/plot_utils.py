# @Author: Andrés Gúrpide <agurpide>
# @Date:   12-16-2026
# @Email:  a.gurpidelasheras@uva.nl
# @Last modified by:   agurpide
# @Last modified time: 12-16-2026


# imports
import numpy as np
import os
from regions import Regions
import pyregion
from collections import OrderedDict
from astropy.io import fits


def plot_regions(region_file, ax, fits_header=None, color=None):
    """Plot regions onto the image from a ds9 file. If the fits file is given the package pyregion is used which will draw text as well.

    Parameteres
    -----------
    region_file: str
        ds9 region file or string with the region to be drawn
    ax: matplotlib.ax
        ax where the regions are to be drawn
    fits_header: astropy.io.fits.Header
        Fits header to convert image coordinates to fk5 (this will draw texts too and it's preferable than ds9)
    """
    if fits is None:
        regs = Regions.read(region_file, format="ds9")
        for reg in regs:
            reg.plot(ax=ax, edgecolor=color)
    else:
        # takes a string as input!
        if os.path.isfile(region_file):
            reg_string = open(region_file, "r").read()
        else:
            reg_string = region_file
        regs = pyregion.parse(reg_string).as_imagecoord(fits_header)
        patch_list, artist_list = regs.get_mpl_patches_texts()

        for p in patch_list:
            if color is not None:
                p.set_edgecolor(color)
            ax.add_patch(p)

        for t in artist_list:
            if color is not None:
                t.set_edgecolor(color)
            ax.add_artist(t)


def remove_ticks(rgb_ax):
    rgb_ax.coords[1].set_auto_axislabel(False)
    rgb_ax.coords[1].set_ticklabel_visible(False)
    rgb_ax.coords[0].set_auto_axislabel(False)
    rgb_ax.coords[0].set_ticklabel_visible(False)
    rgb_ax.coords[0].set_ticks_visible(False)
    rgb_ax.coords[1].set_ticks_visible(False)

def create_arrow_scale(arcsec, pixelarcsec=0.2, Dpc=4.8 * 1e6, width=2, fontsize=18, textabove=15, ystart=10, xstart=2):
    """Creates arrow region content for DS9 with given arcsec scale.
    arcsec : float
        The scale of the arrow in arcseconds.
    pixelarcsec : float, optional
        The pixel scale of the image in arcseconds per pixel. Default is 0.2.
    Dpc : float, optional
        The distance to the object in parsecs. Default is 4.8e6.
    width : int, optional
        The width of the arrow line. Default is 2.
    fontsize : int, optional
        The font size for the scale text. Default is 18.
    textabove : int, optional
        The vertical offset for the scale text above the arrow. Default is 15.
    ystart : int, optional
        The starting y-coordinate for the arrow. Default is 10.
    xstart : int, optional
        The starting x-coordinate for the arrow. Default is 2.
    """

    d = np.tan(arcsec / 3600 / (180.) * np.pi) * Dpc

    scaletext = f"{arcsec}\" ~ {d:.0f} pc"
    length = arcsec / pixelarcsec # divided by 0.2 pixel/arsec for MUSE
    end = xstart + length
    scale_region_content = """# Region file format: DS9 version 4.1
    global color=white dashlist=1 3 width=%d font="helvetica %d normal roman" select=1 highlite=1 dash=0 fixed=0 edit=1 move=1 delete=1 include=1 source=1
    image
    line(%d,%d,%d,%d) # line=1 1
    text(%d, %d) # text={%s}" 
    """%(width, fontsize, xstart, ystart, end, ystart, (xstart + end) /2, ystart + textabove, scaletext)

    return scale_region_content

def create_compass(xend=280,length=50,  width=2, color="white", fontsize=18):
    """ Create a compass region for DS9 with North and East directions.
    Parameters
    ----------
    xend : int, optional
        The ending x-coordinate for the compass. Default is 280.
    length : int, optional
        The length of the compass arrows. Default is 50.
    width : int, optional
        The width of the compass lines. Default is 2.
    color : str, optional
        The color of the compass lines and text. Default is "white".
    fontsize : int, optional
        The font size for the compass text. Default is 18.
    """
    xstart = xend - length
    ystart = 10
    yend = ystart + length
    scale_region_content = """# Region file format: DS9 version 4.1
    global color=%s dashlist=1 3 width=%d font="helvetica %d normal roman" select=1 highlite=1 dash=0 fixed=0 edit=1 move=1 delete=1 include=1 source=1
    image
    line(%d,%d,%d,%d) # line=1 0
    line(%d,%d,%d,%d) # line=0 1
    text(%d,%d) # text={N}
    text(%d,%d) # text={E}
    " 
    """%(color, width, fontsize, xstart, ystart, xend, ystart, xend, ystart, xend, yend, xend, yend + 5, xstart - 5, ystart)

    return scale_region_content


def remove_legend_repetitions(ax):
    """Removes any repetead entries in the legend.
    Parameters
    ----------
    ax : The axis were the repeated entries are to be removed. """
    handles, labels = ax.get_legend_handles_labels()
    by_label = OrderedDict(zip(labels, handles))
    ax.legend(by_label.values(), by_label.keys(), loc='best', prop={'size': 14}, frameon=False)
