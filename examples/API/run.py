from pypka import Titration

params = {
    "structure": "4lzt.pdb",  # Input structure file name
    "ncpus": -1,  # Maximum workers (-1 for physical CPU count)
    "epsin": 15,  # Dielectric constant of the protein
    "ionicstr": 0.1,  # Ionic strength of the medium (M)
    # PB periodic boundary conditions (0 for solvated proteins and 2 for lipidic systems)
    "pbc_dimensions": 0,
}

if __name__ == "__main__":
    tit = Titration(params)
    pH = 7.0
    for site in tit:
        state = site.getProtState(pH)[0]
        print(site.res_name, site.res_number, site.pK, state)
