"""Filter identifiers and SVO metadata queries."""

from enum import Enum
from io import BytesIO

import numpy as np
import requests
from astropy.io.votable import parse, parse_single_table
from astropy.table import Table


SVO_URL = "http://svo2.cab.inta-csic.es/theory/fps3/fps.php"


class FilterID(Enum):
    # Gaia DR3
    GAIA_BP = "GAIA/GAIA3.Gbp/Vega"
    GAIA_G = "GAIA/GAIA3.G/Vega"
    GAIA_RP = "GAIA/GAIA3.Grp/Vega"

    # Pan-STARRS PS1
    PS1_G = "PAN-STARRS/PS1.g/AB"
    PS1_R = "PAN-STARRS/PS1.r/AB"
    PS1_I = "PAN-STARRS/PS1.i/AB"
    PS1_Z = "PAN-STARRS/PS1.z/AB"
    PS1_Y = "PAN-STARRS/PS1.y/AB"

    # CTIO DECam
    DECAM_G = "CTIO/DECam.g/AB"
    DECAM_R = "CTIO/DECam.r/AB"
    DECAM_I = "CTIO/DECam.i/AB"
    DECAM_Z = "CTIO/DECam.z/AB"
    DECAM_Y = "CTIO/DECam.y/AB"

    # Sloan SDSS
    SDSS_U = "SLOAN/SDSS.u/AB"
    SDSS_G = "SLOAN/SDSS.g/AB"
    SDSS_R = "SLOAN/SDSS.r/AB"
    SDSS_I = "SLOAN/SDSS.i/AB"
    SDSS_Z = "SLOAN/SDSS.z/AB"

    # 2MASS
    TWOMASS_J = "2MASS/2MASS.J/Vega"
    TWOMASS_H = "2MASS/2MASS.H/Vega"
    TWOMASS_K = "2MASS/2MASS.Ks/Vega"

    # UKIRT UKIDSS
    UKIRT_Y = "UKIRT/UKIDSS.Y/Vega"
    UKIRT_J = "UKIRT/UKIDSS.J/Vega"
    UKIRT_H = "UKIRT/UKIDSS.H/Vega"
    UKIRT_K = "UKIRT/UKIDSS.K/Vega"

    # Paranal VISTA
    VISTA_Y = "Paranal/VISTA.Y/Vega"
    VISTA_J = "Paranal/VISTA.J/Vega"
    VISTA_H = "Paranal/VISTA.H/Vega"
    VISTA_K = "Paranal/VISTA.Ks/Vega"

    # WISE
    W1 = "WISE/WISE.W1/Vega"
    W2 = "WISE/WISE.W2/Vega"
    W3 = "WISE/WISE.W3/Vega"
    W4 = "WISE/WISE.W4/Vega"


def retrieve_filter_info_by_facility(facility_name):
    """
    Retrieve filter information for a specific facility from the SVO Filter Profile Service.

    This function sends a request to the SVO Filter Profile Service to retrieve filter
    information for a specific astronomical facility or telescope. It parses the response
    and returns the filter information as a table.

    Parameters:
    facility_name (str): The name of the facility or telescope for which filter information is requested.

    Returns:
    astropy.table.Table: A table containing filter information for the specified facility.
    """
    params = {"Facility": facility_name}
    response = requests.get(SVO_URL, params=params, timeout=300)
    votable = parse_single_table(BytesIO(response.content))

    return Table(votable.array)


def retrieve_filter_info_by_instrument(instrument_name):
    """
    Retrieve filter information for a specific instrument from the SVO Filter Profile Service.

    This function sends a request to the SVO Filter Profile Service to retrieve filter
    information for a specific instrument. It parses the response and returns the filter
    information as a table.

    Parameters:
    instrument_name (str): The name of the instrument for which filter information is requested.

    Returns:
    astropy.table.Table: A table containing filter information for the specified instrument.
    """
    params = {"Instrument": instrument_name}
    response = requests.get(SVO_URL, params=params, timeout=300)
    votable = parse_single_table(BytesIO(response.content))

    return Table(votable.array)


def retrieve_filter_info_by_name(filter_id):
    """
    Retrieve filter information by its identifier from the SVO Filter Profile Service.

    This function sends a request to the SVO Filter Profile Service to retrieve
    information about a filter based on its identifier ('PhotCalID'). It parses
    the response and extracts the zero point and effective wavelength of the filter.

    Parameters:
    filter_id (str): The identifier of the filter to retrieve information for.

    Returns:
    tuple: A tuple containing two values:
        - zero_point (float): The zero point magnitude of the filter.
        - wavelength (float): The effective wavelength of the filter in microns.
    """
    params = {"PhotCalID": filter_id, "VERB": 0}
    response = requests.get(SVO_URL, params=params, timeout=300)
    votable = parse(BytesIO(response.content))

    zero_point = np.nan
    wavelength = np.nan
    for param in votable.iter_fields_and_params():
        if param.name == "ZeroPoint":
            zero_point = param.value
        if param.name == "WavelengthEff":
            wavelength = param.value

    return zero_point, wavelength / 10000  # micron
