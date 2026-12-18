class Propellant:
    def __init__(
        self,
        name,
        propellant_table,
        stagnation_temperature,
        specific_gas_constant,
        gamma_chamber,
        gamma_nozzle,
        c_star=None,
    ):
        self.name = name
        self.propellant_table = propellant_table
        self.stagnation_temperature = stagnation_temperature
        self.specific_gas_constant = specific_gas_constant
        self.gamma_chamber = gamma_chamber
        self.gamma_nozzle = gamma_nozzle
        self.c_star = c_star

    def get_propellant_data(self, key=None):
        data = {
            'propellant_table': self.propellant_table,
            'stagnation_temperature': self.stagnation_temperature,
            'specific_gas_constant': self.specific_gas_constant,
            'gamma_chamber': self.gamma_chamber,
            'gamma_nozzle': self.gamma_nozzle,
            'c_star': self.c_star,
        }
        if key is None:
            return data
        return data.get(key)

def default_apcp():
    return Propellant(
        name='APCP',
        propellant_table = [
            (0.103, 0.779, 8.875, 0.619),
            (0.779, 2.572, 7.553, -0.009),
            (2.572, 5.930, 3.841, 0.688),
            (5.930, 8.502, 17.2, -0.148),
            (8.502, 11.20, 4.775, 0.442),
        ],
        stagnation_temperature=1650,
        specific_gas_constant=220.0,
        gamma_chamber=1.30,
        gamma_nozzle=1.05,
        c_star=1500,
    )

def Nakka_KNSB():
    # Richard Nakka's KNSB data
    return Propellant(
        name='NakkaKNSB',
        propellant_table = [
            (0.103, 0.779, 8.875, 0.619),
            (0.779, 2.572, 7.553, -0.009),
            (2.572, 5.930, 3.841, 0.688),
            (5.930, 8.502, 17.2, -0.148),
            (8.502, 11.20, 4.775, 0.442),
        ],
        stagnation_temperature=1600,
        specific_gas_constant=208.53,
        gamma_chamber=1.32,
        gamma_nozzle=1.042,
        c_star=890, 
    )