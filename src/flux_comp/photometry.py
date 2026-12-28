"""Survey catalog queries and photometry ingestion."""

import astropy.units as u
import flux_comp.uhs as uhs
import numpy as np
import requests
from astropy.coordinates import SkyCoord
from astroquery.sdss import SDSS
from astroquery.ukidss import Ukidss
from astroquery.vizier import Vizier
from astroquery.vsa import Vsa

from .conversions import calculate_separation
from .filters import FilterID


class _PhotometryMixin:
    def add_featured_photometry(self, ra, dec, radius=5):
        """
        Add photometric data from various surveys to the WaveFlux instance.

        This method attempts to add photometric data from multiple surveys,
        including Pan-STARRS, NSC, DES, 2MASS, UKIDSS, VHS, and AllWISE, to the
        WaveFlux instance based on the specified celestial coordinates.

        Parameters:
        - ra (float): The right ascension (RA) coordinate in degrees.
        - dec (float): The declination (Dec) coordinate in degrees.
        - radius (float, optional): The search radius in arcseconds. Default is 5.

        Note:
        - Photometric data is added if available for each survey, and the method
          attempts to add data from one survey if another does not provide results.

        Example:
        ```
        wave_flux = WaveFlux()
        wave_flux.add_featured_photometry(120.0, 45.0, radius=10)
        ```
        """
        if not self.add_panstarrs_photometry(ra, dec, radius):
            if not self.add_nsc_photometry(ra, dec, radius):
                self.add_des_photometry(ra, dec, radius)

        if not self.add_2mass_photometry(ra, dec, radius):
            if not self.add_ukidss_photometry(ra, dec, radius):
                self.add_vhs_photometry(ra, dec, radius)

        self.add_allwise_photometry(ra, dec, radius)

    def add_gaia_photometry(self, ra, dec, radius=5, omit_bands=[]):
        """
        Add Gaia photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the Gaia DR3 catalog for photometric data (BP, G, RP) based on the
        given celestial coordinates (RA, Dec) and a specified search radius. If the query returns
        valid photometric data, it adds the Gaia photometry to the WaveFlux instance. The method
        returns True if Gaia photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).

        Returns:
        bool: True if Gaia photometry was added successfully, False otherwise.
        """

        def _has_value(x) -> bool:
            """True if x is a real, unmasked, non-NaN scalar."""
            if np.ma.is_masked(x):
                return False
            try:
                return np.isfinite(x)
            except TypeError:
                # If x isn't numeric, treat as missing
                return False

        coords = SkyCoord(ra, dec, unit=u.deg)
        radius *= u.arcsec
        v = Vizier(columns=["+_r", "Source", "BPmag", "e_BPmag", "Gmag", "e_Gmag", "RPmag", "e_RPmag"])
        tables = v.query_region(coords, radius=radius, catalog="I/355/gaiadr3")
        if tables:
            table = tables[0]
            row = table[0]
            bp = row["BPmag"]
            g = row["Gmag"]
            rp = row["RPmag"]
            e_bp = row["e_BPmag"]
            e_g = row["e_Gmag"]
            e_rp = row["e_RPmag"]
            len1 = len(self.data)
            if _has_value(e_bp) and ("BP" not in omit_bands):
                self.add(FilterID.GAIA_BP.value, bp, e_bp, "Gaia BP")
            if _has_value(e_g) and ("G" not in omit_bands):
                self.add(FilterID.GAIA_G.value, g, e_g, "Gaia G")
            if _has_value(e_rp) and ("RP" not in omit_bands):
                self.add(FilterID.GAIA_RP.value, rp, e_rp, "Gaia RP")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_panstarrs_photometry(self, ra, dec, radius=5, omit_bands=[]):
        """
        Add Pan-STARRS photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the Pan-STARRS DR2 catalog for photometric data (g, r, i, z, y) based
        on the given celestial coordinates (RA, Dec) and a specified search radius. If the query
        returns valid photometric data, it adds the Pan-STARRS photometry to the WaveFlux instance
        for the specified bands. The method returns True if Pan-STARRS photometry was successfully
        added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve
            ('grizy' for all bands, or a subset of them, e.g., 'gr' for g and r bands).

        Returns:
        bool: True if Pan-STARRS photometry was added successfully, False otherwise.
        """
        if dec < -30:
            return
        radius *= u.arcsec
        query_url = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"
        payload = {"ra": ra, "dec": dec, "radius": radius.to(u.deg).value, "nStackDetections.gte": 1}
        response = requests.get(query_url, params=payload, timeout=300)

        try:
            table = ascii.read(response.text, format="csv")
        except:
            return False

        if len(table) > 0:
            table.sort("distance")
            row = table[0]
            g = row["gMeanPSFMag"]
            r = row["rMeanPSFMag"]
            i = row["iMeanPSFMag"]
            z = row["zMeanPSFMag"]
            y = row["yMeanPSFMag"]
            e_g = row["gMeanPSFMagErr"]
            e_r = row["rMeanPSFMagErr"]
            e_i = row["iMeanPSFMagErr"]
            e_z = row["zMeanPSFMagErr"]
            e_y = row["yMeanPSFMagErr"]
            len1 = len(self.data)
            if e_g > -999 and "g" not in omit_bands:
                self.add(FilterID.PS1_G.value, g, e_g, "PS1 g")
            if e_r > -999 and "r" not in omit_bands:
                self.add(FilterID.PS1_R.value, r, e_r, "PS1 r")
            if e_i > -999 and "i" not in omit_bands:
                self.add(FilterID.PS1_I.value, i, e_i, "PS1 i")
            if e_z > -999 and "z" not in omit_bands:
                self.add(FilterID.PS1_Z.value, z, e_z, "PS1 z")
            if e_y > -999 and "y" not in omit_bands:
                self.add(FilterID.PS1_Y.value, y, e_y, "PS1 y")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_nsc_photometry(self, ra, dec, radius=5, omit_bands=[]):
        """
        Add NOIRLab Source Catalog (NSC) photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the NOIRLab Source Catalog (NSC) DR2 for photometric data (g, r, i, z, y) based on
        the given celestial coordinates (RA, Dec) and a specified search radius. If the query returns valid
        photometric data, it adds the NSC photometry to the WaveFlux instance for the specified bands. The
        method returns True if NSC photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('grizy' for
            all bands, or a subset of them, e.g., 'gr' for g and r bands).

        Returns:
        bool: True if NSC photometry was added successfully, False otherwise.
        """
        radius *= u.arcsec
        query_url = "https://datalab.noirlab.edu/tap/sync"
        adql = f"""
            SELECT id, ra, dec, gmag, rmag, imag, zmag, ymag, gerr, rerr, ierr, zerr, yerr
            FROM   nsc_dr2.object
            WHERE  't'=q3c_radial_query(ra, dec, {ra}, {dec}, {radius.to(u.deg).value})
            """
        payload = {"request": "doQuery", "lang": "ADQL", "format": "csv", "query": adql}
        response = requests.get(query_url, params=payload, timeout=300)
        table = ascii.read(response.text, format="csv")
        if table and len(table) > 0:
            table.add_column(calculate_separation(ra, dec, table["ra"], table["dec"]), name="distance")
            table.sort("distance")
            row = table[0]
            g = row["gmag"]
            r = row["rmag"]
            i = row["imag"]
            z = row["zmag"]
            y = row["ymag"]
            e_g = row["gerr"]
            e_r = row["rerr"]
            e_i = row["ierr"]
            e_z = row["zerr"]
            e_y = row["yerr"]
            len1 = len(self.data)
            if e_g < 9.9 and "g" not in omit_bands:
                self.add(FilterID.DECAM_G.value, g, e_g, "NSC g")
            if e_r < 9.9 and "r" not in omit_bands:
                self.add(FilterID.DECAM_R.value, r, e_r, "NSC r")
            if e_i < 9.9 and "i" not in omit_bands:
                self.add(FilterID.DECAM_I.value, i, e_i, "NSC i")
            if e_z < 9.9 and "z" not in omit_bands:
                self.add(FilterID.DECAM_Z.value, z, e_z, "NSC z")
            if e_y < 9.9 and "y" not in omit_bands:
                self.add(FilterID.DECAM_Y.value, y, e_y, "NSC y")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_des_photometry(self, ra, dec, radius=5, omit_bands=[], dereddened=False):
        """
        Add Dark Energy Survey (DES) photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the Dark Energy Survey (DES) DR2 catalog for photometric data (g, r, i, z, Y) based
        on the given celestial coordinates (RA, Dec) and a specified search radius. If the query returns
        valid photometric data, it adds the DES photometry to the WaveFlux instance for the specified bands.
        The method returns True if DES photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('grizy' for
            all bands, or a subset of them, e.g., 'gr' for g and r bands).

        Returns:
        bool: True if DES photometry was added successfully, False otherwise.
        """
        coords = SkyCoord(ra, dec, unit=u.deg)
        radius *= u.arcsec
        v = Vizier(columns=["+_r", "DES", "gmag", "e_gmag", "rmag", "e_rmag", "imag", "e_imag", "zmag", "e_zmag", "Ymag", "e_Ymag", "gFlag", "rFlag", "iFlag", "zFlag", "yFlag", "gmag0", "rmag0", "imag0", "zmag0", "Ymag0"])
        tables = v.query_region(coords, radius=radius, catalog="II/371/des_dr2")
        if tables:
            table = tables[0]
            row = table[0]
            g = row["gmag0"] if dereddened else row["gmag"]
            r = row["rmag0"] if dereddened else row["rmag"]
            i = row["imag0"] if dereddened else row["imag"]
            z = row["zmag0"] if dereddened else row["zmag"]
            y = row["Ymag0"] if dereddened else row["Ymag"]
            e_g = row["e_gmag"]
            e_r = row["e_rmag"]
            e_i = row["e_imag"]
            e_z = row["e_zmag"]
            e_y = row["e_Ymag"]
            len1 = len(self.data)
            if row["gFlag"] <= 3 and "g" not in omit_bands:
                self.add(FilterID.DECAM_G.value, g, e_g, "DES g")
            if row["rFlag"] <= 3 and "r" not in omit_bands:
                self.add(FilterID.DECAM_R.value, r, e_r, "DES r")
            if row["iFlag"] <= 3 and "i" not in omit_bands:
                self.add(FilterID.DECAM_I.value, i, e_i, "DES i")
            if row["zFlag"] <= 3 and "z" not in omit_bands:
                self.add(FilterID.DECAM_Z.value, z, e_z, "DES z")
            if row["yFlag"] <= 3 and "y" not in omit_bands:
                self.add(FilterID.DECAM_Y.value, y, e_y, "DES Y")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_sdss_photometry(self, ra, dec, radius=5, omit_bands=[]):
        """
        Add Sloan Digital Sky Survey (SDSS) photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the Sloan Digital Sky Survey (SDSS) DR17 for photometric data (u, g, r, i, z) based
        on the given celestial coordinates (RA, Dec) and a specified search radius. If the query returns
        valid photometric data, it adds the SDSS photometry to the WaveFlux instance for the specified bands.
        The method returns True if SDSS photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('ugriz' for
            all bands, or a subset of them, e.g., 'ug' for u and g bands).

        Returns:
        bool: True if SDSS photometry was added successfully, False otherwise.
        """
        coords = SkyCoord(ra, dec, unit=u.deg)
        radius *= u.arcsec
        table = SDSS.query_region(coords, radius=radius, data_release=17, fields=["ra", "dec", "u", "g", "r", "i", "z", "Err_u", "Err_g", "Err_r", "Err_i", "Err_z"])
        if table and len(table) > 0:
            table.add_column(calculate_separation(ra, dec, table["ra"], table["dec"]), name="distance")
            table.sort("distance")
            row = table[0]
            U = row["u"]
            g = row["g"]
            r = row["r"]
            i = row["i"]
            z = row["z"]
            e_u = row["Err_u"]
            e_g = row["Err_g"]
            e_r = row["Err_r"]
            e_i = row["Err_i"]
            e_z = row["Err_z"]
            len1 = len(self.data)
            if "u" not in omit_bands:
                self.add(FilterID.SDSS_U.value, U, e_u, "SDSS u")
            if "g" not in omit_bands:
                self.add(FilterID.SDSS_G.value, g, e_g, "SDSS g")
            if "r" not in omit_bands:
                self.add(FilterID.SDSS_R.value, r, e_r, "SDSS r")
            if "i" not in omit_bands:
                self.add(FilterID.SDSS_I.value, i, e_i, "SDSS i")
            if "z" not in omit_bands:
                self.add(FilterID.SDSS_Z.value, z, e_z, "SDSS z")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_2mass_photometry(self, ra, dec, radius=5, omit_bands=[]):
        """
        Add Two Micron All-Sky Survey (2MASS) photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the Two Micron All-Sky Survey (2MASS) catalog for photometric data (J, H, K) based
        on the given celestial coordinates (RA, Dec) and a specified search radius. If the query returns
        valid photometric data, it adds the 2MASS photometry to the WaveFlux instance for the specified bands.
        The method returns True if 2MASS photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('JHK' for
            all bands, or a subset of them, e.g., 'JK' for J and K bands).

        Returns:
        bool: True if 2MASS photometry was added successfully, False otherwise.
        """
        coords = SkyCoord(ra, dec, unit=u.deg)
        radius *= u.arcsec
        v = Vizier(columns=["+_r", "2MASS", "Jmag", "e_Jmag", "Hmag", "e_Hmag", "Kmag", "e_Kmag"])
        tables = v.query_region(coords, radius=radius, catalog="II/246/out")
        if tables:
            table = tables[0].filled(np.nan)
            row = table[0]
            j = row["Jmag"]
            h = row["Hmag"]
            k = row["Kmag"]
            e_j = row["e_Jmag"]
            e_h = row["e_Hmag"]
            e_k = row["e_Kmag"]
            len1 = len(self.data)
            if ~np.isnan(e_j) and "J" not in omit_bands:
                self.add(FilterID.TWOMASS_J.value, j, e_j, "2MASS J")
            if ~np.isnan(e_h) and "H" not in omit_bands:
                self.add(FilterID.TWOMASS_H.value, h, e_h, "2MASS H")
            if ~np.isnan(e_k) and "K" not in omit_bands:
                self.add(FilterID.TWOMASS_K.value, k, e_k, "2MASS Ks")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_ukidss_photometry(self, ra, dec, radius=5, omit_bands=[], programme_id="LAS", dereddened=False):
        """
        Add United Kingdom Infrared Telescope (UKIRT) Infrared Deep Sky Survey (UKIDSS) photometry to the WaveFlux instance
        based on the specified coordinates.

        This method queries the UKIDSS DR11 catalog for infrared photometric data (Y, J, H, K) based on the given celestial
        coordinates (RA, Dec) and a specified search radius. If the query returns valid photometric data, it adds the
        UKIDSS photometry to the WaveFlux instance for the specified bands. The method returns True if UKIDSS photometry
        was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('JHK' for all bands, or
            a subset of them, e.g., 'JK' for J and K bands).
        programme_id (str, optional): Must be one of the following: 'LAS', 'GPS', 'GCS', 'DXS', 'UDS'

        Returns:
        bool: True if UKIDSS photometry was added successfully, False otherwise.
        """
        if dec < -5:
            return
        coords = SkyCoord(ra, dec, unit=u.deg)
        radius *= u.arcsec
        table = Ukidss.query_region(coords, radius=radius, database="UKIDSSDR11PLUS", programme_id=programme_id)
        if table:
            table.sort("distance")
            row = table[0]
            y = row["yAperMag3"] - row["aY"] if dereddened else row["yAperMag3"]
            j = row["jAperMag3"] - row["aJ"] if dereddened else row["jAperMag3"]
            h = row["hAperMag3"] - row["aH"] if dereddened else row["hAperMag3"]
            k = row["kAperMag3"] - row["aK"] if dereddened else row["kAperMag3"]
            e_y = row["yAperMag3Err"]
            e_j = row["jAperMag3Err"]
            e_h = row["hAperMag3Err"]
            e_k = row["kAperMag3Err"]
            len1 = len(self.data)
            if e_y > -999 and "Y" not in omit_bands:
                self.add(FilterID.UKIRT_Y.value, y, e_y, "UKIDSS Y")
            if e_j > -999 and "J" not in omit_bands:
                self.add(FilterID.UKIRT_J.value, j, e_j, "UKIDSS J")
            if e_h > -999 and "H" not in omit_bands:
                self.add(FilterID.UKIRT_H.value, h, e_h, "UKIDSS H")
            if e_k > -999 and "K" not in omit_bands:
                self.add(FilterID.UKIRT_K.value, k, e_k, "UKIDSS K")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_uhs_photometry(self, ra, dec, radius=5, omit_bands=[], dereddened=False):
        """
        Add United Kingdom Infrared Telescope (UKIRT) Hemisphere Survey (UHS) photometry to the WaveFlux instance
        based on the specified coordinates.

        This method queries the UHS DR3 catalog for infrared photometric data (J, H, K) based on the given celestial
        coordinates (RA, Dec) and a specified search radius. If the query returns valid photometric data, it adds the
        UKIDSS photometry to the WaveFlux instance for the specified bands. The method returns True if UHS photometry
        was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('JHK' for all bands, or
            a subset of them, e.g., 'J' for J band).

        Returns:
        bool: True if UHS photometry was added successfully, False otherwise.
        """
        if dec < -5:
            return
        table = uhs.query_region(ra, dec, radius=radius, database="UHSDR3")
        if table:
            row = table[0]
            j = row["JAPERMAG3"] - row["AJ"] if dereddened else row["JAPERMAG3"]
            h = row["HAPERMAG3"] - row["AH"] if dereddened else row["HAPERMAG3"]
            k = row["KAPERMAG3"] - row["AK"] if dereddened else row["KAPERMAG3"]
            e_j = row["JAPERMAG3ERR"]
            e_h = row["HAPERMAG3ERR"]
            e_k = row["KAPERMAG3ERR"]
            len1 = len(self.data)
            if e_j > -999 and "J" not in omit_bands:
                self.add(FilterID.UKIRT_J.value, j, e_j, "UHS J")
            if e_h > -999 and "H" not in omit_bands:
                self.add(FilterID.UKIRT_H.value, h, e_h, "UHS H")
            if e_k > -999 and "K" not in omit_bands:
                self.add(FilterID.UKIRT_K.value, k, e_k, "UHS K")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def _add_vista(self, ra, dec, radius, omit_bands, dereddened, survey, database):
        """Use the nearest VISTA source and the shared aperture-3 quality rules."""
        if dec > 5:
            return
        coords = SkyCoord(ra, dec, unit=u.deg)
        Vsa.TIMEOUT = 3000
        table = Vsa.query_region(coords, radius=radius * u.arcsec,
                                 database=database, programme_id=survey)
        if not table:
            return False
        table.sort("distance")
        row = table[0]
        before = len(self.data)
        for band, suffix, filter_id in (
            ("Y", "Y", FilterID.VISTA_Y),
            ("J", "J", FilterID.VISTA_J),
            ("H", "H", FilterID.VISTA_H),
            ("K", "Ks", FilterID.VISTA_K),
        ):
            column = suffix.lower() + "AperMag3"
            error = row[column + "Err"]
            if band not in omit_bands and error > -999:
                magnitude = row[column] - row["a" + suffix] if dereddened else row[column]
                self.add(filter_id.value, magnitude, error, f"{survey} {suffix}")
        return len(self.data) > before

    def add_vhs_photometry(self, ra, dec, radius=5, omit_bands=[], dereddened=False):
        """
        Add VISTA Hemisphere Survey (VHS) photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the VHS DR7 catalog for infrared photometric data (Y, J, H, Ks) based on the given celestial
        coordinates (RA, Dec) and a specified search radius. If the query returns valid photometric data, it adds
        the VHS photometry to the WaveFlux instance for the specified bands. The method returns True if VHS
        photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('JHK' for all bands,
            or a subset of them, e.g., 'JK' for J and Ks bands).

        Returns:
        bool: True if VHS photometry was added successfully, False otherwise.
        """
        return self._add_vista(ra, dec, radius, omit_bands, dereddened, "VHS", "VHSDR7")

    def add_viking_photometry(self, ra, dec, radius=5, omit_bands=[], dereddened=False):
        """
        Add VISTA Kilo-Degree Infrared Galaxy Survey (VIKING) photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the VIKING catalog for infrared photometric data (Y, J, H, Ks) based on the given celestial
        coordinates (RA, Dec) and a specified search radius. If the query returns valid photometric data, it adds
        the VIKING photometry to the WaveFlux instance for the specified bands. The method returns True if VIKING
        photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('JHK' for all bands,
            or a subset of them, e.g., 'JK' for J and Ks bands).

        Returns:
        bool: True if VIKING photometry was added successfully, False otherwise.
        """
        return self._add_vista(ra, dec, radius, omit_bands, dereddened, "VIKING", "VIKINGDR5")

    def add_vvv_photometry(self, ra, dec, radius=5, omit_bands=[], dereddened=False):
        """
        Add VISTA Variables in the Via Lactea Survey (VVV) photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the VVV catalog for infrared photometric data (Y, J, H, Ks) based on the given celestial
        coordinates (RA, Dec) and a specified search radius. If the query returns valid photometric data, it adds
        the VVV photometry to the WaveFlux instance for the specified bands. The method returns True if VVV
        photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('JHK' for all bands,
            or a subset of them, e.g., 'JK' for J and Ks bands).

        Returns:
        bool: True if VVV photometry was added successfully, False otherwise.
        """
        return self._add_vista(ra, dec, radius, omit_bands, dereddened, "VVV", "VVVDR5")

    def add_allwise_photometry(self, ra, dec, radius=5, omit_bands=[]):
        """
        Add AllWISE photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the AllWISE catalog for photometric data (W1, W2, W3) based on the given celestial
        coordinates (RA, Dec) and a specified search radius. If the query returns valid photometric data, it adds
        the AllWISE photometry to the WaveFlux instance for the specified bands. The method returns True if AllWISE
        photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('W1W2W3' for all bands,
            or a subset of them, e.g., 'W1W2' for W1 and W2 bands).

        Returns:
        bool: True if AllWISE photometry was added successfully, False otherwise.
        """
        coords = SkyCoord(ra, dec, unit=u.deg)
        radius *= u.arcsec
        v = Vizier(columns=["+_r", "AllWISE", "W1mag", "e_W1mag", "W2mag", "e_W2mag", "W3mag", "e_W3mag", "W4mag", "e_W4mag", "Jmag", "e_Jmag", "Hmag", "e_Hmag", "Kmag", "e_Kmag"])
        tables = v.query_region(coords, radius=radius, catalog="II/328/allwise")
        if tables:
            table = tables[0].filled(np.nan)
            row = table[0]
            w1 = row["W1mag"]
            w2 = row["W2mag"]
            w3 = row["W3mag"]
            w4 = row["W4mag"]
            e_w1 = row["e_W1mag"]
            e_w2 = row["e_W2mag"]
            e_w3 = row["e_W3mag"]
            e_w4 = row["e_W4mag"]
            len1 = len(self.data)
            if ~np.isnan(e_w1) and "W1" not in omit_bands:
                self.add(FilterID.W1.value, w1, e_w1, "W1")
            if ~np.isnan(e_w2) and "W2" not in omit_bands:
                self.add(FilterID.W2.value, w2, e_w2, "W2")
            if ~np.isnan(e_w3) and "W3" not in omit_bands:
                self.add(FilterID.W3.value, w3, e_w3, "W3")
            if ~np.isnan(e_w4) and "W4" not in omit_bands:
                self.add(FilterID.W4.value, w4, e_w4, "W4")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_catwise_photometry(self, ra, dec, radius=5, omit_bands=[]):
        """
        Add CatWISE photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the CatWISE catalog for photometric data (W1, W2) based on the given celestial
        coordinates (RA, Dec) and a specified search radius. If the query returns valid photometric data, it adds
        the CatWISE photometry to the WaveFlux instance for the specified bands. The method returns True if CatWISE
        photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('W1W2' for both bands,
            or a subset of them, e.g., 'W1' for W1 band).

        Returns:
        bool: True if CatWISE photometry was added successfully, False otherwise.
        """
        coords = SkyCoord(ra, dec, unit=u.deg)
        radius *= u.arcsec
        v = Vizier(columns=["+_r", "Name", "W1mproPM", "e_W1mproPM", "W2mproPM", "e_W2mproPM"])
        tables = v.query_region(coords, radius=radius, catalog="II/365/catwise")
        if tables:
            table = tables[0].filled(np.nan)
            row = table[0]
            w1 = row["W1mproPM"]
            w2 = row["W2mproPM"]
            e_w1 = row["e_W1mproPM"]
            e_w2 = row["e_W2mproPM"]
            len1 = len(self.data)
            if ~np.isnan(e_w1) and "W1" not in omit_bands:
                self.add(FilterID.W1.value, w1, e_w1, "CW1")
            if ~np.isnan(e_w2) and "W2" not in omit_bands:
                self.add(FilterID.W2.value, w2, e_w2, "CW2")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False
