# Theoretical Methodology & Mathematical Formulation

This document outlines the physical principles and mathematical formulations underlying the automated post-processing pipeline. The algorithms bridge raw Eulerian multiphase flow data with macroscopic jet morphology and microscopic atomization statistics.

---

## 1. Global Jet Kinematics & Dimensionless Groups

To contextualize the operational regime of the solid swirling jet, the pipeline initially evaluates the fundamental dimensionless numbers at the injection orifice ($z = 0$). 

Assuming a characteristic discharge diameter $D_0$ and a nominal axial velocity $v_0$, the Reynolds, Weber, and Ohnesorge numbers are computed as:

$$Re = \frac{\rho_l v_0 D_0}{\mu_l}$$

$$We = \frac{\rho_l v_0^2 D_0}{\sigma}$$

$$Oh = \frac{\mu_l}{\sqrt{\rho_l \sigma D_0}}$$

### Momentum Fluxes and Swirl Intensity
The structural evolution of a swirling jet, including the onset of vortex breakdown and centrifugal expansion, is governed by the ratio of angular to axial momentum fluxes. 

The integrated axial momentum flux ($G_x$) and angular momentum flux ($G_\theta$) across a radial cross-section are defined as:

$$G_x = \int_{A} \rho_l u_x^2 \, dA$$

$$G_\theta = \int_{A} \rho_l u_x u_\theta r \, dA$$

The algorithms compute two distinct Swirl Numbers to track the jet's spatial evolution along the dimensionless axial coordinate $x/R_0$:
* **Local Swirl Number:** Evaluates the local flux ratio at any given slice.
* **Global Swirl Number:** Normalizes the local angular momentum against the initial axial momentum at the discharge orifice ($G_{x,0}$), which is critical for verifying momentum conservation.

$$S_{local}(x) = \frac{G_\theta(x)}{R_0 G_x(x)} \quad , \quad S_{global}(x) = \frac{G_\theta(x)}{R_0 G_{x,0}}$$

---

## 2. Morphological Boundary Extraction

Extracting the continuous spatial envelope of a highly turbulent jet from raw PLIC (Piecewise Linear Interface Calculation) point clouds requires robust filtering to separate the intact liquid core from early shed droplets.

### The 98th-Percentile Envelope Filter
The domain is discretized into axial bins. Within each bin, the maximum radial coordinate of the continuous core is isolated using a moving 98th-percentile filter. This yields a statistically smoothed outer jet envelope, $R_{max}(x)$, which ignores sparse spatial noise.

### Breakup Length ($L_b$) Identification
The primary Breakup Length is identified mathematically rather than visually. The algorithm computes the spatial derivative of the smoothed envelope. Breakup is registered at the axial coordinate where the radial expansion gradient exceeds a dynamic kinematic threshold, indicating the catastrophic rupture of the liquid film:

$$\left| \frac{d R_{max}}{dx} \right| > \text{Threshold}$$

### Effective Spray Half-Angle
The stabilized spray half-angle ($\theta/2$) is extracted by performing a linear regression on the $R_{max}(x)$ envelope within the stabilized region immediately preceding the primary breakup zone.

---

## 3. Topological Clustering & Microscopic Atomization

To evaluate secondary atomization, the unstructured spatial data is regularized via a custom 3D voxelization routine, creating a structured Cartesian grid where liquid presence is determined by the Volume of Fluid (VOF) fraction $f \ge 0.5$.

### Graph-Theory Clustering (26-Connectivity)
Isolated fluid structures are identified using a 3D connected-components algorithm. Two adjacent voxels are considered part of the same fluid structure if they share a face, edge, or vertex (26-connectivity neighborhood). 

### Inertia Tensor & Aspect Ratio Filtering
Under extreme aerodynamic shear, fluid structures tear off as highly elongated ligaments that have not yet stabilized into droplets. Including these transient structures artificially skews vaporization metrics.

To mathematically isolate stable droplets, the script evaluates the 3D inertia tensor for every identified fluid cluster and extracts the principal axis lengths. The Aspect Ratio ($AR$) is defined as the ratio of the major axis ($L_{major}$) to the minor axis ($L_{minor}$):

$$AR = \frac{L_{major}}{L_{minor}}$$

Structures are classified using a strict threshold:
* **Stable Droplets:** $AR \le 1.6$
* **Transient Ligaments:** $AR > 1.6$

### Equivalent Diameters and SMD
For the isolated droplet population, the equivalent spherical diameter ($D_{eq}$) is computed from the integrated voxel volume ($V$):

$$D_{eq} = \left( \frac{6V}{\pi} \right)^{1/3}$$

Finally, the post-processing pipeline evaluates the distribution of these diameters to compute the Arithmetic Mean Diameter ($D_{10}$) and the Sauter Mean Diameter ($D_{32}$), which represents the equivalent ratio of volume to surface area critical for combustion and heat transfer analysis:

$$D_{10} = \frac{\sum D_{eq}}{N}$$

$$D_{32} = \frac{\sum D_{eq}^3}{\sum D_{eq}^2}$$
