"""Spectral feature annotations."""


class Features:

    def __init__(self):
        self.features = [{"id": "h2o", "label": "H$_2$O", "type": "band", "wavelengths": [0.925, 0.95]}, {"id": "h2o", "label": "H$_2$O", "type": "band", "wavelengths": [1.08, 1.2]},
                         {"id": "h2o", "label": "H$_2$O", "type": "band", "wavelengths": [1.325, 1.55]}, {"id": "h2o", "label": "H$_2$O", "type": "band", "wavelengths": [1.72, 2.14]},
                         {"id": "ch4", "label": "CH$_4$", "type": "band", "wavelengths": [1.1, 1.24]}, {"id": "ch4", "label": "CH$_4$", "type": "band", "wavelengths": [1.28, 1.44]},
                         {"id": "ch4", "label": "CH$_4$", "type": "band", "wavelengths": [1.6, 1.76]}, {"id": "ch4", "label": "CH$_4$", "type": "band", "wavelengths": [2.2, 2.35]},
                         {"id": "co", "label": "CO", "type": "band", "wavelengths": [2.29, 2.39]}, {"id": "tio", "label": "TiO", "type": "band", "wavelengths": [0.6569, 0.6852]},
                         {"id": "tio", "label": "TiO", "type": "band", "wavelengths": [0.705, 0.727]}, {"id": "tio", "label": "TiO", "type": "band", "wavelengths": [0.76, 0.8]},
                         {"id": "tio", "label": "TiO", "type": "band", "wavelengths": [0.825, 0.831]}, {"id": "tio", "label": "TiO", "type": "band", "wavelengths": [0.845, 0.86]},
                         {"id": "vo", "label": "VO", "type": "band", "wavelengths": [1.04, 1.08]}, {"id": "young vo", "label": "VO", "type": "band", "wavelengths": [1.17, 1.2]},
                         {"id": "cah", "label": "CaH", "type": "band", "wavelengths": [0.6346, 0.639]}, {"id": "cah", "label": "CaH", "type": "band", "wavelengths": [0.675, 0.705]},
                         {"id": "crh", "label": "CrH", "type": "band", "wavelengths": [0.8611, 0.8681]}, {"id": "feh", "label": "FeH", "type": "band", "wavelengths": [0.8692, 0.875]},
                         {"id": "feh", "label": "FeH", "type": "band", "wavelengths": [0.98, 1.03]}, {"id": "feh", "label": "FeH", "type": "band", "wavelengths": [1.19, 1.25]},
                         {"id": "feh", "label": "FeH", "type": "band", "wavelengths": [1.57, 1.64]}, {"id": "h2", "label": "H$_2$", "type": "band", "wavelengths": [1.5, 2.4]},
                         {"id": "sb", "label": "*", "type": "band", "wavelengths": [1.6, 1.64]}, {"id": "h", "label": "H I", "type": "line", "wavelengths": [1.004, 1.005]},
                         {"id": "h", "label": "H I", "type": "line", "wavelengths": [1.093, 1.094]}, {"id": "h", "label": "H I", "type": "line", "wavelengths": [1.281, 1.282]},
                         {"id": "h", "label": "H I", "type": "line", "wavelengths": [1.944, 1.945]}, {"id": "h", "label": "H I", "type": "line", "wavelengths": [2.166, 2.166]},
                         {"id": "na", "label": "Na I", "type": "line", "wavelengths": [0.8186, 0.8195]}, {"id": "na", "label": "Na I", "type": "line", "wavelengths": [1.136, 1.137]},
                         {"id": "na", "label": "Na I", "type": "line", "wavelengths": [2.206, 2.209]}, {"id": "cs", "label": "Cs I", "type": "line", "wavelengths": [0.8521, 0.8521]},
                         {"id": "cs", "label": "Cs I", "type": "line", "wavelengths": [0.8943, 0.8943]}, {"id": "rb", "label": "Rb I", "type": "line", "wavelengths": [0.78, 0.78]},
                         {"id": "rb", "label": "Rb I", "type": "line", "wavelengths": [0.7948, 0.7948]}, {"id": "mg", "label": "Mg I", "type": "line", "wavelengths": [1.7113336, 1.7113336]},
                         {"id": "mg", "label": "Mg I", "type": "line", "wavelengths": [1.5745017, 1.577015]}, {"id": "mg", "label": "Mg I", "type": "line", "wavelengths": [1.4881595, 1.4881847, 1.5029098, 1.5044356]},
                         {"id": "mg", "label": "Mg I", "type": "line", "wavelengths": [1.1831422, 1.2086969]}, {"id": "ca", "label": "Ca I", "type": "line", "wavelengths": [0.6573, 0.6573]},
                         {"id": "ca", "label": "Ca I", "type": "line", "wavelengths": [2.26311, 2.265741]}, {"id": "ca", "label": "Ca I", "type": "line", "wavelengths": [1.978219, 1.985852, 1.986764]},
                         {"id": "ca", "label": "Ca I", "type": "line", "wavelengths": [1.931447, 1.94583, 1.951105]}, {"id": "caii", "label": "Ca II", "type": "line", "wavelengths": [1.184224, 1.195301]},
                         {"id": "caii", "label": "Ca II", "type": "line", "wavelengths": [0.985746, 0.993409]}, {"id": "al", "label": "Al I", "type": "line", "wavelengths": [1.672351, 1.675511]},
                         {"id": "al", "label": "Al I", "type": "line", "wavelengths": [1.3127006, 1.3154345]}, {"id": "fe", "label": "Fe I", "type": "line", "wavelengths": [1.5081407, 1.549457]},
                         {"id": "fe", "label": "Fe I", "type": "line", "wavelengths": [1.25604314, 1.28832892]},
                         {"id": "fe", "label": "Fe I", "type": "line", "wavelengths": [1.14254467, 1.15967616, 1.16107501, 1.16414462, 1.16931726, 1.18860965, 1.18873357, 1.19763233]},
                         {"id": "k", "label": "K I", "type": "line", "wavelengths": [0.7699, 0.7665]}, {"id": "k", "label": "K I", "type": "line", "wavelengths": [1.169, 1.177]},
                         {"id": "k", "label": "K I", "type": "line", "wavelengths": [1.244, 1.252]}]

    def get_all_features(self):
        return self.features

    def get_m_features(self):
        return self.select_features(["k", "na", "feh", "tio", "co", "h2o", "h2"])

    def get_l_features(self):
        return self.select_features(["k", "na", "feh", "tio", "co", "h2o", "h2"])

    def get_t_features(self):
        return self.select_features(["k", "ch4", "h2o", "h2"])

    def get_young_features(self):
        return self.select_features(["vo", "young vo"])

    def get_binary_features(self):
        return self.select_features(["sb"])

    def select_features(self, to_select):
        features = []
        for feature in self.features:
            if feature["id"] in to_select:
                features.append(feature)
        return features
