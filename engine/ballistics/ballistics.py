ATMOSPHERIC_PRESSURE: 101325
GAS_CONSTANT: 8314.462618

class SolidMotor:
    def __init__(self, diameter, length, mass, propellant_grain, nozzle, ambient_pressure = 101325):
        self.internal_diameter = diameter
        self.length = length
        self.mass = mass
        self.propellant_grain = propellant_grain
        self.nozzle = nozzle
        self.ambient_pressure = ambient_pressure

        self.data = self.propellant_grain.propellant.get_propellant_data()
        self.R = self.data.get('specific_gas_constant', 287.0)
        self.T0 = self.data.get('stagnation_temperature', 300.0)

        self.time = 0.0
        self.regression_rate = 0.0
        self.mass_flow = 0.0
        self.thrust = 0.0
        self.chamber_pressure, self.stocked_gas_mass = self.initial_state()

    def initial_state(self, air_temperature=300.0, air_gas_constant=287.0):
        """Estado inicial da câmara antes da ignição: ar a pressão ambiente.
        Retorna (chamber_pressure [Pa], stocked_gas_mass [kg])."""
        chamber_pressure = self.ambient_pressure
        free_volume = self.get_chamber_free_volume()
        air_density = chamber_pressure / (air_gas_constant * air_temperature)
        stocked_gas_mass = air_density * free_volume
        return chamber_pressure, stocked_gas_mass

    def get_chamber_stocked_gas_mass(self):
        generated_mass = self.propellant_grain.get_burn_area() * self.propellant_grain.get_regression_rate(self.chamber_pressure) * self.propellant_grain.grain_density
        exit_mass = self.nozzle.get_exit_mass()
        stocked_gas_mass = generated_mass - exit_mass
        return stocked_gas_mass

    def get_chamber_free_volume(self):
        chamber_free_volume = self.propellant_grain.get_port_area() * self.length 
        return chamber_free_volume

    def get_pressure_by_density(self, chamber_gas_density, atmospheric_pressure=None):
        stagnation_temperature = self.propellant_grain.get_propellant_data('stagnation_temperature')
        chamber_pressure = chamber_gas_density * GAS_CONSTANT * stagnation_temperature
        return chamber_pressure + ATMOSPHERIC_PRESSURE

    def get_pressure_by_kn(self, burn_area, throat_area, atmospheric_pressure=None, chamber_pressure=None):
        """Pressão de equilíbrio pela relação de Kn. Retorna em MPa."""
        grain = self.propellant_grain
        prop = grain.propellant
        rho = grain.grain_density
        c_star = prop.get_propellant_data('c_star')
        table = prop.get_propellant_data('propellant_table')

        if chamber_pressure is None:
            chamber_pressure = self.chamber_pressure
        p_mpa = chamber_pressure / 1e6
        p_mpa = min(max(p_mpa, table[0][0]), table[-1][1])

        a, n = table[-1][2], table[-1][3]
        for p_min, p_max, a_i, n_i in table:
            if p_min <= p_mpa <= p_max:
                a, n = a_i, n_i
                break

        kn = burn_area / throat_area
        return (kn * c_star * rho * a * 1e-9) ** (1.0 / (1.0 - n))