"""Circular Gaussian and Moffat point-spread functions.

FWHM, aperture radii and offsets must use the same spatial units. Both
profiles are normalized to unit total flux; EER is the enclosed flux fraction.
"""

from abc import ABC, abstractmethod

import astropy.units as u
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, least_squares
from scipy.signal import fftconvolve
from scipy.stats import ncx2


class PSF(ABC):
    """Base class for circular point-spread functions."""

    def __init__(self, fwhm, fwhm_err=None):
        if not np.isscalar(fwhm) or not np.isfinite(fwhm) or fwhm <= 0:
            raise ValueError("fwhm must be a positive finite scalar")
        self.fwhm = float(fwhm)
        self.fwhm_err = self._optional_error(fwhm_err, "fwhm_err")

    @staticmethod
    def _optional_error(value, name):
        if value is None:
            return None
        if not np.isscalar(value) or not np.isfinite(value) or value < 0:
            raise ValueError(f"{name} must be a finite non-negative scalar")
        return float(value)

    @abstractmethod
    def _resample(self, rng):
        """Return a new PSF with parameters drawn from their Gaussian errors.

        Parameters without an error stay fixed; draws outside the valid
        parameter range are redrawn.
        """

    @abstractmethod
    def eer(self, radius, rinner=0):
        """Return the fraction of total flux in a centered circular annulus.

        radius and rinner are the outer and inner radii, in the same units as
        fwhm. Either may be an array; rinner must not exceed radius. The default
        rinner=0 gives the flux within the centered aperture.
        """

    @abstractmethod
    def flux_fraction(self, radius, offset=0):
        """Return the fraction inside a circular aperture at an offset.

        radius and offset are non-negative scalars in the same units as fwhm.
        """

    def estimate_intrinsic_radius(self, radius):
        """Estimate the intrinsic Gaussian half-maximum radius.

        radius is the observed half-maximum radius (half the observed FWHM),
        not an aperture or half-light radius. The returned radius uses the same
        units and convention. A radius smaller than half the PSF FWHM cannot be
        reproduced; equality represents a point source and returns zero.
        """
        raise NotImplementedError

    @abstractmethod
    def _radial_profile(self, radius):
        """Return the unnormalized, peak-one profile at the given radii."""

    def _kernel(self, pixscale, half):
        """Return a unit-sum square PSF kernel with an odd side of 2*half + 1."""
        y, x = np.mgrid[-half:half + 1, -half:half + 1]
        kernel = self._radial_profile(np.hypot(x, y) * pixscale)
        return kernel / kernel.sum()

    def fit_gaussian_source(self, image, radius=None, center=None, fit_background=True,
                            n_samples=200, seed=None):
        """Fit a circular Gaussian source blurred by this PSF to an MPDAF image.

        The fit is restricted to pixels within radius of center, so the image
        may be much larger than the source. radius is in arcsec (default
        5 * fwhm) and fwhm must also be in arcsec. center is (y, x) in pixels
        (default: the brightest valid pixel, which must belong to the source).
        Masked pixels and pixels without a positive finite variance are ignored.
        Without a variance extension, pixels are weighted equally and the
        errors are scaled by the reduced chi-squared.

        The model is amplitude * (unit-peak Gaussian convolved with the PSF) +
        constant background; with fit_background=False the background is fixed
        to zero (reported with zero error). The PSF kernel is truncated at 10 FWHM and
        renormalized. Returns a dict with the amplitude, centroid x and y
        (image pixels), background, intrinsic_fwhm (arcsec) and 1-sigma errors
        (err_ keys), plus the scipy result under "fit" and the fitted "radius".

        If the PSF has fwhm_err and/or beta_err, the fit is repeated n_samples
        times with PSF parameters drawn from those errors (seed sets the random
        generator), keeping the data fixed. The result then also holds
        fwhm_samples, the median and 16th/84th percentiles of the recovered
        intrinsic FWHM (intrinsic_fwhm_median/_low/_high) and
        err_intrinsic_fwhm_psf, half the 16-84 percentile range. This error
        reflects only the PSF uncertainty; err_intrinsic_fwhm is the fit's
        statistical error for the nominal PSF.
        """
        steps = np.abs(np.asarray(image.get_step(unit=u.arcsec), dtype=float))
        if not np.all(np.isfinite(steps)) or np.any(steps <= 0) or not np.isclose(
                steps[0], steps[1], rtol=1e-2):
            raise ValueError("image must have finite, positive, square pixels")
        pixscale = float(steps.mean())
        if radius is None:
            radius = 5 * self.fwhm
        if not np.isscalar(radius) or not np.isfinite(radius) or radius <= 0:
            raise ValueError("radius must be a positive finite scalar")

        data = np.ma.filled(np.ma.asarray(image.data, dtype=float), np.nan)
        if image.var is None:
            err = np.ones_like(data)
        else:
            variance = np.ma.filled(np.ma.asarray(image.var, dtype=float), np.nan)
            err = np.sqrt(np.where(variance > 0, variance, np.nan))
            err[~np.isfinite(data)] = np.nan
        if not np.isfinite(data).any():
            raise ValueError("image has no valid pixels")

        if center is None:
            center = np.unravel_index(np.nanargmax(data), data.shape)
        center = np.asarray(center, dtype=float)
        if center.shape != (2,) or not np.all(np.isfinite(center)):
            raise ValueError("center must be a finite (y, x) pair")

        y, x = np.indices(data.shape)
        inside = np.hypot(y - center[0], x - center[1]) * pixscale <= radius
        if not inside.any():
            raise ValueError("no pixels lie within radius of center")
        rows, cols = np.where(inside)
        window = (slice(rows.min(), rows.max() + 1), slice(cols.min(), cols.max() + 1))
        cutout = np.where(inside, data, np.nan)[window]
        cutout_err = np.where(inside, err, np.nan)[window]

        result = self._fit_arrays(cutout, cutout_err, pixscale,
                                  scale_errors=image.var is None,
                                  fit_background=fit_background)
        result["x"] += window[1].start
        result["y"] += window[0].start
        result["radius"] = radius
        result["window"] = window
        result["center"] = tuple(center)

        if self.fwhm_err or getattr(self, "beta_err", None):
            if not isinstance(n_samples, (int, np.integer)) or n_samples < 10:
                raise ValueError("n_samples must be an integer of at least 10")
            rng = np.random.default_rng(seed)
            samples = np.array([
                self._resample(rng)._fit_arrays(
                    cutout, cutout_err, pixscale, scale_errors=image.var is None,
                    fit_background=fit_background)["intrinsic_fwhm"]
                for _ in range(n_samples)])
            low, median, high = np.percentile(samples, [16, 50, 84])
            result.update({
                "fwhm_samples": samples,
                "intrinsic_fwhm_median": median,
                "intrinsic_fwhm_low": low,
                "intrinsic_fwhm_high": high,
                "err_intrinsic_fwhm_psf": (high - low) / 2,
            })
        return result

    def plot_gaussian_fit(self, image, result, fig=None):
        """Plot data, best-fit model and residuals from fit_gaussian_source.

        image must be the image passed to the fit and result its returned dict.
        The panels cover the fitted window, with data and model sharing a color
        scale, residuals in units of the pixel error (NaN where not fitted), and
        the fitted centroid and radius marked. Returns the matplotlib figure.
        """
        import matplotlib.pyplot as plt

        rows, cols = result["window"]
        data = np.ma.filled(np.ma.asarray(image.data, dtype=float), np.nan)[result["window"]]
        extent = (cols.start - 0.5, cols.stop - 0.5, rows.start - 0.5, rows.stop - 0.5)
        fig = fig or plt.figure(figsize=(18 if "fwhm_samples" in result else 14, 4.5))
        has_samples = "fwhm_samples" in result
        axes = fig.subplots(1, 4 if has_samples else 3)
        for ax in axes[1:3]:
            ax.sharex(axes[0])
            ax.sharey(axes[0])

        vmax = np.nanmax(data)
        vmin = min(np.nanmin(data), 0)
        panels = [("Data", data, dict(vmin=vmin, vmax=vmax, cmap="viridis")),
                  ("Model", result["model"], dict(vmin=vmin, vmax=vmax, cmap="viridis")),
                  ("Residual / error", result["residual"], dict(cmap="RdBu_r"))]
        limit = np.nanmax(np.abs(result["residual"]))
        panels[2][2].update(vmin=-limit, vmax=limit)

        pixscale = float(np.mean(np.abs(image.get_step(unit=u.arcsec))))
        for ax, (title, values, options) in zip(axes[:3], panels):
            artist = ax.imshow(values, origin="lower", extent=extent, **options)
            fig.colorbar(artist, ax=ax, fraction=0.046, pad=0.04)
            ax.plot(result["x"], result["y"], "k+", ms=12)
            ax.set_title(title)
            ax.set_xlabel("x [pixel]")
        axes[0].set_ylabel("y [pixel]")
        axes[0].add_patch(plt.Circle(
            (result["center"][1], result["center"][0]), result["radius"] / pixscale,
            fill=False, ls="--", color="w", lw=1))
        title = (f"Intrinsic FWHM = {result['intrinsic_fwhm']:.3f} "
                 f"± {result['err_intrinsic_fwhm']:.3f} arcsec")
        if has_samples:
            ax = axes[3]
            ax.hist(result["fwhm_samples"], bins="auto", color="0.7", edgecolor="k")
            ax.axvline(result["intrinsic_fwhm_median"], color="C3", label="median")
            for key in ("intrinsic_fwhm_low", "intrinsic_fwhm_high"):
                ax.axvline(result[key], color="C3", ls="--")
            ax.axvline(result["intrinsic_fwhm"], color="C0", ls=":", label="nominal PSF")
            ax.set_xlabel("Intrinsic FWHM [arcsec]")
            ax.set_ylabel("Resamples")
            ax.set_title("PSF resampling")
            ax.legend()
            title += (f"; PSF resampling: {result['intrinsic_fwhm_median']:.3f} "
                      f"+{result['intrinsic_fwhm_high'] - result['intrinsic_fwhm_median']:.3f} "
                      f"-{result['intrinsic_fwhm_median'] - result['intrinsic_fwhm_low']:.3f}")
        fig.suptitle(title)
        if has_samples:
            fig.subplots_adjust(wspace=0.5)
        return fig

    def _fit_arrays(self, data, err, pixscale, scale_errors=False, fit_background=True):
        """Fit the blurred Gaussian model to 2D arrays; invalid pixels are NaN."""
        data = np.asarray(data, dtype=float)
        err = np.asarray(err, dtype=float)
        if data.ndim != 2 or err.shape != data.shape:
            raise ValueError("data and err must be 2D arrays of the same shape")
        if not np.isscalar(pixscale) or not np.isfinite(pixscale) or pixscale <= 0:
            raise ValueError("pixscale must be a positive finite scalar")
        good = np.isfinite(data) & np.isfinite(err) & (err > 0)
        if good.sum() < 6:
            raise ValueError("at least 6 valid pixels are required for the fit")

        ny, nx = data.shape
        half = int(np.ceil(10 * self.fwhm / pixscale))
        kernel = self._kernel(pixscale, half)

        # Pad the source model so the convolution is valid up to the cutout edges.
        y, x = np.mgrid[-half:ny + half, -half:nx + half]
        crop = (slice(half, half + ny), slice(half, half + nx))
        to_sigma = 2 * np.sqrt(2 * np.log(2))

        def model(params):
            amplitude, x0, y0, sigma = params[:4]
            background = params[4] if fit_background else 0.0
            source = np.exp(-0.5 * ((x - x0)**2 + (y - y0)**2) / sigma**2)
            return amplitude * fftconvolve(source, kernel, mode="same")[crop] + background

        def residual(params):
            return (model(params)[good] - data[good]) / err[good]

        masked = np.where(good, data, -np.inf)
        y_peak, x_peak = np.unravel_index(np.argmax(masked), data.shape)
        background0 = np.median(data[good]) if fit_background else 0.0
        sigma0 = max(0.3, self.fwhm / pixscale / to_sigma)
        unit_peak = model([1, x_peak, y_peak, sigma0, 0]).max()
        amplitude0 = max(data[y_peak, x_peak] - background0, 1e-12) / unit_peak

        lower = [0, 0, 0, 0.02, -np.inf]
        upper = [np.inf, nx - 1, ny - 1, max(nx, ny), np.inf]
        start = [amplitude0, x_peak, y_peak, sigma0, background0]
        if not fit_background:
            lower, upper, start = lower[:4], upper[:4], start[:4]
        fit = least_squares(residual, start, bounds=(lower, upper), x_scale="jac")

        covariance = np.linalg.pinv(fit.jac.T @ fit.jac)
        if scale_errors:
            covariance *= 2 * fit.cost / max(good.sum() - len(fit.x), 1)
        errors = np.sqrt(np.diag(covariance))
        amplitude, x0, y0, sigma = fit.x[:4]
        return {
            "amplitude": amplitude,
            "x": x0,
            "y": y0,
            "background": fit.x[4] if fit_background else 0.0,
            "intrinsic_fwhm": to_sigma * sigma * pixscale,
            "err_amplitude": errors[0],
            "err_x": errors[1],
            "err_y": errors[2],
            "err_background": errors[4] if fit_background else 0.0,
            "err_intrinsic_fwhm": to_sigma * errors[3] * pixscale,
            "fit": fit,
            "model": model(fit.x),
            "residual": np.where(good, (model(fit.x) - data) / err, np.nan),
        }

    @staticmethod
    def _radii(radius):
        radius = np.asarray(radius, dtype=float)
        if np.any(~np.isfinite(radius)) or np.any(radius < 0):
            raise ValueError("radius must be finite and non-negative")
        return radius

    @classmethod
    def _annulus(cls, radius, rinner):
        radius = cls._radii(radius)
        rinner = cls._radii(rinner)
        if np.any(rinner > radius):
            raise ValueError("inner radius must not exceed outer radius")
        return radius, rinner

    @staticmethod
    def _aperture(radius, offset):
        if not np.isscalar(radius) or not np.isfinite(radius) or radius < 0:
            raise ValueError("radius must be a finite non-negative scalar")
        if not np.isscalar(offset) or not np.isfinite(offset) or offset < 0:
            raise ValueError("offset must be a finite non-negative scalar")
        return float(radius), float(offset)

    def _intrinsic_radius_input(self, radius):
        radius, _ = self._aperture(radius, 0)
        if radius < self.fwhm / 2:
            raise ValueError("observed radius must be at least half the PSF FWHM")
        return radius


class Moffat(PSF):
    """Circular Moffat PSF with a positive FWHM and beta > 1.

    fwhm_err and beta_err are optional 1-sigma uncertainties used by
    fit_gaussian_source to propagate the PSF uncertainty; they are treated as
    independent and Gaussian.
    """

    def __init__(self, fwhm, beta, fwhm_err=None, beta_err=None):
        super().__init__(fwhm, fwhm_err)
        if not np.isscalar(beta) or not np.isfinite(beta) or beta <= 1:
            raise ValueError("beta must be a finite scalar greater than 1")
        self.beta = float(beta)
        self.beta_err = self._optional_error(beta_err, "beta_err")
        self.alpha = self.fwhm / (2 * np.sqrt(np.expm1(np.log(2) / self.beta)))

    def _resample(self, rng):
        fwhm, beta = self.fwhm, self.beta
        while self.fwhm_err:
            fwhm = rng.normal(self.fwhm, self.fwhm_err)
            if fwhm > 0:
                break
        while self.beta_err:
            beta = rng.normal(self.beta, self.beta_err)
            if beta > 1:
                break
        return Moffat(fwhm, beta)

    def eer(self, radius, rinner=0):
        """Fraction in a centered annulus; radii may be broadcastable arrays."""
        radius, rinner = self._annulus(radius, rinner)
        inner_log = np.log1p((rinner / self.alpha)**2)
        log_ratio = np.log1p(
            (radius - rinner) * (radius + rinner) / (self.alpha**2 + rinner**2)
        )
        return np.exp((1 - self.beta) * inner_log) * -np.expm1((1 - self.beta) * log_ratio)

    def flux_fraction(self, radius, offset=0):
        """Fraction enclosed by a circular aperture at the given offset."""
        radius, offset = self._aperture(radius, offset)
        if radius == 0:
            return 0.0
        if offset == 0:
            return float(self.eer(radius))

        # A centered inner disk is entirely inside the aperture when offset < radius.
        inner = radius - offset
        enclosed = float(self.eer(inner)) if inner > 0 else 0.0
        r_min = abs(inner)
        r_max = radius + offset
        norm = (self.beta - 1) / (np.pi * self.alpha**2)

        def integrand(r):
            cos_theta = np.clip(
                (r**2 + offset**2 - radius**2) / (2 * r * offset), -1, 1
            )
            profile = norm * (1 + (r / self.alpha)**2)**(-self.beta)
            return 2 * np.arccos(cos_theta) * profile * r

        partial, _ = quad(integrand, r_min, r_max, epsabs=1e-10, epsrel=1e-10)
        return enclosed + partial

    def estimate_intrinsic_radius(self, radius):
        """Deconvolve an observed half-maximum radius; see PSF for details."""
        radius = self._intrinsic_radius_input(radius)
        if radius == self.fwhm / 2:
            return 0.0

        a = (radius / self.alpha)**2
        scale = np.sqrt(self.beta)

        # A Moffat profile is a mixture of Gaussians; Gaussian convolution
        # adds the intrinsic variance to each component's variance.
        def half_max_difference(fraction_squared):
            if fraction_squared == 0:
                return np.exp(-self.beta * np.log1p(a)) - 0.5
            c = fraction_squared * a / np.log(2)

            def integrand(y):
                z = y / scale
                if z > 700:
                    return 0.0
                t = self.beta * np.exp(z)
                weight = np.exp(self.beta * (z - np.expm1(z)))
                width = 1 + c * t
                return weight * (np.exp(-a * t / width) - 0.5) * (1 + c * self.beta) / width

            return (quad(integrand, -np.inf, 0, epsabs=1e-11, epsrel=1e-11)[0]
                    + quad(integrand, 0, np.inf, epsabs=1e-11, epsrel=1e-11)[0])

        fraction_squared = brentq(half_max_difference, 0, 1, xtol=1e-14)
        return radius * np.sqrt(fraction_squared)

    def _radial_profile(self, radius):
        return (1 + (radius / self.alpha)**2)**(-self.beta)


class Gaussian(PSF):
    """Circular Gaussian PSF parameterized by its FWHM and optional 1-sigma error."""

    def __init__(self, fwhm, fwhm_err=None):
        super().__init__(fwhm, fwhm_err)
        self.sigma = self.fwhm / (2 * np.sqrt(2 * np.log(2)))

    def _resample(self, rng):
        fwhm = self.fwhm
        while self.fwhm_err:
            fwhm = rng.normal(self.fwhm, self.fwhm_err)
            if fwhm > 0:
                break
        return Gaussian(fwhm)

    def eer(self, radius, rinner=0):
        """Fraction in a centered annulus; radii may be broadcastable arrays."""
        radius, rinner = self._annulus(radius, rinner)
        inner_exponent = -0.5 * (rinner / self.sigma)**2
        difference = -0.5 * (radius - rinner) * (radius + rinner) / self.sigma**2
        return np.exp(inner_exponent) * -np.expm1(difference)

    def flux_fraction(self, radius, offset=0):
        """Fraction enclosed by a circular aperture at the given offset."""
        radius, offset = self._aperture(radius, offset)
        if radius == 0:
            return 0.0
        if offset == 0:
            return float(self.eer(radius))
        return float(ncx2.cdf((radius / self.sigma)**2, df=2,
                              nc=(offset / self.sigma)**2))

    def estimate_intrinsic_radius(self, radius):
        """Deconvolve an observed half-maximum radius; see PSF for details."""
        radius = self._intrinsic_radius_input(radius)
        psf_radius = self.fwhm / 2
        return np.sqrt(radius - psf_radius) * np.sqrt(radius + psf_radius)

    def _radial_profile(self, radius):
        return np.exp(-0.5 * (radius / self.sigma)**2)
