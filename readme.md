# Finite Volume Method Simulation

**Program:** `prog.exe` 

**Authors:** Léonard Gaudin [(leonard.gaudin@etu.toulouse-inp.fr)](mailto:leonard.gaudin@etu.toulouse-inp.fr) – Othmane Filali – Benjamin Haguenauer  

**Institution:** Toulouse INP – ENSEEIHT  

---

## Overview

This program simulates the **mixing of two components in a reactor** using the **Finite Volume Method (FVM)**.

The simulation produces `.vts` files that can be visualized with **ParaView** to observe the evolution of concentration fields over time.

---

## Project Structure

```
.
├── Makefile                    # Build configuration			
├── README.md
├── bin                         # Executable (after compilation)
├── inputs                      # Input parameters
│   └── donnees_entree.dat
├── outputs                     # Simulation outputs
│   ├── conc_max.dat
│   ├── conc_moy.dat
│   ├── concentration.dat
│   └── concentration_theo.dat
├── src                         # Source code
│   ├── VTSWriter.f90
│   ├── m_type.f90
│   ├── main.f90
│   └── subroutines.f90

````

---

## Compilation

To compile the program, run in bash:

```bash
make clean
make
````

---

##  Running the Simulation

1. Edit the input file:

```
donnees_entree.dat
```

**Important:** You must strictly respect the order of parameters in this file, otherwise the program may fail.

2. Run the executable:

```bash
./prog.exe
```

---

## Output & Visualization

The program generates files like:

```
sol_000000.vts
sol_000001.vts
...
```
Where each file correspond to a timestep

### Visualizing with ParaView

Open Paraview, by running in bash:

```bash
paraview &
```

Then open the `.vts` files to visualize the simulation.

---

## Extracting Concentration Profiles

You can export concentration profiles using:

```c
ecrire_conc(conc_file, C, a1, k, coord);
```

### Parameters

| Parameter   | Description                                |
| ----------- | ------------------------------------------ |
| `conc_file` | Output file name                           |
| `C`         | Concentration array                        |
| `a1`        | Structure containing simulation parameters |
| `k`         | Index of row or column                     |
| `coord`     | Direction (1 = row, 2 = column)            |

Call this function inside `main()` at the desired simulation step.

---

## Special Cases

### Pure Diffusion

* Set velocity to zero everywhere:

```text
u = 0
v = 0
```

---

### Pure Advection

* Disable diffusion:

```text
kappa = 0
```

#### Horizontal advection:

```text
u = alpha
v = 0
```

#### Vertical advection:

```text
u = 0
v = alpha
```

---

## Notes

* Modify initial conditions in the source code:
  * Comment sections labeled **"Cas normal"**
  * Uncomment sections labeled **"Validation"**
* Adjust velocity and concentration fields depending on the scenario.

---

## Requirements

* C compiler (e.g., `gcc`)
* `make`
* [ParaView](https://www.paraview.org/) for visualization

---

## Tips

* Start with simple cases (pure diffusion or advection) to validate results
* Use ParaView filters for better analysis
* Export profiles to compare with analytical solutions

---