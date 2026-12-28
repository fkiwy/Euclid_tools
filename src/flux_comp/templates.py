"""Readers for bundled spectral template libraries."""

import os
import re
from os.path import isfile, join

import astropy.units as u
import numpy as np
from astropy.io import fits

from .spectra import trim
from .waveflux import WaveFlux


class TemplateProvider:

    def __init__(self):
        self.module_path = os.path.dirname(__file__)

    def get_Kesseli_2017_templates(self, wave_range=None, spt=None, smooth_window=None, print_template_info=True):
        print("Loading Kesseli+2017 templates ...")
        template_dir = join(self.module_path, "templates/Kesseli+2017/")
        template_paths = [template_dir + f for f in os.listdir(template_dir) if f.endswith(".fits") and isfile(join(template_dir, f))]
        templates = []
        for template_path in template_paths:
            template_info = self.extract_Kesseli_2017_template_info(template_path)
            if spt and not template_info.startswith(spt):
                continue
            if print_template_info:
                print(template_info)
            template = fits.open(template_path)
            data = template[1].data
            wavelength = (10 ** data["LogLam"]) * u.AA
            flux = data["Flux"] * u.erg / u.s / u.cm ** 2 / u.AA
            uncertainty = data["PropErr"] * u.erg / u.s / u.cm ** 2 / u.AA
            wf = WaveFlux(template_info, wavelength, flux, uncertainty)
            if wave_range:
                wf.trim(wave_range[0], wave_range[1])
            if smooth_window:
                wf.smooth(smooth_window)
            templates.append(wf)
        return templates

    def extract_Kesseli_2017_template_info(self, file_name):
        pattern = re.compile(r".+?([A-Z]\d+)_([-+]?\d+\.\d+)?_?(\w+)?\.fits")
        match = pattern.match(file_name)
        if match:
            spectral_type = match.group(1)
            metallicity = match.group(2)
            class_info = match.group(3)
            if metallicity:
                return f"{spectral_type}, [Fe/H]={metallicity}, {class_info}"
            else:
                return f"{spectral_type}, {class_info}"
        else:
            pattern_short = re.compile(r".+?([A-Z]\d+)\.fits")
            match = pattern_short.match(file_name)
            if match:
                spectral_type = match.group(1)
                return spectral_type
            else:
                return ""

    def get_Theissen_2022_templates(self, wave_range=None, spt=None, smooth_window=None, print_template_info=True):
        print("Loading Theissen+2022 templates ...")
        template_dir = join(self.module_path, "templates/Theissen+2022/")
        template_paths = [template_dir + f for f in os.listdir(template_dir) if f.endswith(".fits") and isfile(join(template_dir, f))]
        templates = []
        for template_path in template_paths:
            template_info = self.extract_Theissen_2022_template_info(template_path)
            if spt and not template_info.startswith(spt):
                continue
            if print_template_info:
                print(template_info)
            # Apply identical native-pixel boundaries to the wavelength,
            # flux and uncertainty of each order before concatenation. Do not
            # use an already-trimmed wavelength array to slice native errors.
            segments = []
            with fits.open(template_path) as template:
                data = template[0].data
                for order, lower, upper in ((3, 1.00, 1.15), (2, 1.15, 1.33),
                                            (1, 1.43, 1.80), (0, 1.93, 2.40)):
                    native_wave, native_flux, native_unc = data[order, :3]
                    wave, flux = trim(native_wave, native_flux, lower, upper)
                    _, uncertainty = trim(native_wave, native_unc, lower, upper)
                    segments.append(np.stack((wave, flux, uncertainty)))
            wavelength, flux, uncertainty = np.concatenate(segments, axis=1)
            wavelength = wavelength * u.um
            flux = flux * u.Jy
            uncertainty = uncertainty * u.Jy
            wf = WaveFlux(template_info, wavelength, flux, uncertainty, model_params={"spt": template_info})
            if wave_range:
                wf.trim(wave_range[0], wave_range[1])
            if smooth_window:
                wf.smooth(smooth_window)
            templates.append(wf)
        return templates

    def extract_Theissen_2022_template_info(self, file_name):
        pattern = re.compile(r".+?([A-Z]\d+).+?\.fits")
        match = pattern.match(file_name)
        if match:
            spectral_type = match.group(1)
            return f"{spectral_type}"
        else:
            return ""

    def get_Burgasser_2017_templates(self, wave_range=None, spt=None, smooth_window=None, print_template_info=True):
        print("Loading Burgasser+2017 templates ...")
        template_dir = join(self.module_path, "templates/Burgasser+2017/")
        template_paths = [template_dir + f for f in os.listdir(template_dir) if f.endswith(".fits") and isfile(join(template_dir, f))]
        templates = []
        for template_path in template_paths:
            template_info = self.extract_Burgasser_2017_template_info(template_path)
            if spt and not template_info.startswith(spt):
                continue
            if print_template_info:
                print(template_info)
            template = fits.open(template_path)
            data = template[0].data
            wavelength = data[0] * u.um
            flux = data[1] * u.Jy
            uncertainty = data[2] * u.Jy
            wf = WaveFlux(template_info, wavelength, flux, uncertainty, model_params={"spt": template_info})
            if wave_range:
                wf.trim(wave_range[0], wave_range[1])
            if smooth_window:
                wf.smooth(smooth_window)
            templates.append(wf)
        return templates

    def extract_Burgasser_2017_template_info(self, file_name):
        pattern = re.compile(r".+?([A-Z]\d+).+?\.fits")
        match = pattern.match(file_name)
        if match:
            spectral_type = match.group(1)
            return f"{spectral_type}"
        else:
            return ""
