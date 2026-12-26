# Fresnel Diffraction

**Author:** Harsh Ravindra Gharote  
**Roll No:** 250121016

---

## 1. Introduction

Diffraction is a fundamental wave phenomenon that occurs when a wave encounters an obstacle or a slit that is comparable in size to its wavelength. It manifests as the bending and spreading of waves into the region of the geometrical shadow of the obstacle. The study of diffraction is crucial in physical optics, determining the resolution limits of optical instruments, understanding wave propagation, and designing optical components like gratings and lenses. Fresnel diffraction, or near-field diffraction, occurs when the observation plane is relatively close to the diffracting aperture, meaning the curvature of the wavefronts must be taken into account.

## 2. Aim and objectives

The primary aim of this investigation is to simulate and analyze the near-field (Fresnel) diffraction pattern of a rectangular aperture using a computational approach. The specific objectives are:

- To model the physical phenomenon of Fresnel diffraction computationally using MATLAB.
- To apply the angular spectrum method and transfer function approach for wave propagation.
- To observe how the intensity distribution evolves at different propagation distances ($z = 25$ mm, $50$ mm, and $100$ mm).
- To validate the simulation by observing energy conservation and Fresnel number trends.

## 3. Theory

The Huygens-Fresnel principle states that every point on a wavefront acts as a source of secondary spherical wavelets. The amplitude of the optical field at any point ahead of the wavefront is the superposition of all these secondary wavelets, taking into account their relative phases and amplitudes.

When the observation plane is near the aperture, the Fraunhofer (far-field) approximation is invalid. Instead, we use the Fresnel approximation, which assumes a paraxial regime where the terms higher than second order in the phase expansion of the spherical wave are neglected. The diffraction process can then be viewed as a linear, shift-invariant system, allowing the field at a distance $z$ to be computed via a convolution operation or by multiplying spatial frequencies with a specific transfer function.

## 4. Mathematical model

The theoretical foundation of this model relies on the Fresnel-Kirchhoff Diffraction Integral. Let the complex amplitude distribution at the aperture plane ($z=0$) be $U_0(x, y)$. The distance $r$ from a source point in the aperture to a point in the observation plane is exactly $r = \sqrt{z^2 + (x-x')^2 + (y-y')^2}$. In the Fresnel paraxial approximation, this distance is expanded using the binomial theorem, retaining up to the quadratic terms, yielding $r \approx z + \frac{(x-x')^2 + (y-y')^2}{2z}$.

Using the wavenumber $k = 2\pi/\lambda$ and the standard imaginary unit $i = \sqrt{-1}$, the field $U(x, y, z)$ at a distance $z$ is given by the convolution of $U_0$ with the free-space impulse response $h(x,y)$:

$$U(x, y, z) = \int\int_{-\infty}^{\infty} U_0(x', y') h(x - x', y - y') \, dx' \, dy'$$

where the impulse response is defined as $h(x,y) = \frac{e^{ikz}}{i \lambda z} \exp\left(i \frac{k}{2z} (x^2 + y^2)\right)$.

In the spatial-frequency domain, this convolution is mathematically equivalent to multiplying the Fourier transform of the aperture field by the Fresnel Transfer Function $H(f_x, f_y)$:

$$H(f_x, f_y) = \exp(i k z) \exp(-i \pi \lambda z (f_x^2 + f_y^2))$$

where $f_x$ and $f_y$ are the spatial frequencies. The propagated optical field is then obtained via the inverse Fourier transform of this product:

$$U(x, y, z) = \mathcal{F}^{-1} \{ \mathcal{F}\{U_0(x,y)\} \cdot H(f_x, f_y) \}$$

To obtain the final form of the spatial-frequency spectrum without the integral, we analytically evaluate the Fourier transform of the initial aperture field $\mathcal{F}\{U_0(x,y)\}$.

For a rectangular slit of width $a$ and height $b$, the initial field $U_0(x,y)$ is defined as 1 for $|x| \le a/2$ and $|y| \le b/2$, and 0 otherwise. The 2D Fourier transform of this rectangular aperture evaluates exactly to the product of two sinc functions:

$$\mathcal{F}\{U_0(x,y)\} = a b \left[ \frac{\sin(\pi a f_x)}{\pi a f_x} \right] \left[ \frac{\sin(\pi b f_y)}{\pi b f_y} \right]$$

*\*Note: Using the normalized sinc function definition $\text{sinc}(\theta) = \frac{\sin(\pi \theta)}{\pi \theta}$.*

By substituting this closed-form solution back into the equation and multiplying it by the Fresnel transfer function $H(f_x, f_y)$, we get the explicit, integral-free final form of the Fourier transform of the propagated field at distance $z$:

$$\tilde{U}(f_x, f_y, z) = a b \left[ \frac{\sin(\pi a f_x)}{\pi a f_x} \right] \left[ \frac{\sin(\pi b f_y)}{\pi b f_y} \right] e^{i k z} e^{-i \pi \lambda z (f_x^2 + f_y^2)}$$

Where:

- $\tilde{U}(f_x, f_y, z)$ is the Fourier transform of the optical field at the observation plane $z$.
- $a$ and $b$ are the physical dimensions of the rectangular slit.
- The bracketed sine terms represent the continuous angular spectrum generated by the rectangular aperture geometry.
- The exponential terms represent the Fresnel transfer function that modifies the phase of each spatial frequency component as it propagates through free space.

## 5. MATLAB methodology

The computational model is executed in MATLAB using discrete spatial grids and the Fast Fourier Transform (FFT) algorithm. The methodology proceeds in detail as follows:

1. **Parameter Initialization:** The script initializes the physical dimensions, setting wavelength $\lambda = 532$ nm, slit width $a = 1.0$ mm, slit height $b = 0.6$ mm, grid dimension $N = 128$, and the spatial sampling interval $dx = 10 \, \mu$m.
2. **Coordinate Grids Setup:** A physical 2D spatial grid $(X, Y)$ is defined spanning the total length $L = N \times dx$, utilizing the `meshgrid` function.
3. **Aperture Definition:** The binary mask representing the rectangular slit $U_0$ is initialized as a zero matrix. Elements inside the slit boundary ($|X| \le a/2$ and $|Y| \le b/2$) are strictly set to 1.
4. **Spatial-Frequency Domain:** Corresponding spatial-frequency grids $(FX, FY)$ are defined using the frequency sampling interval $df = 1 / L$.
5. **Wave Propagation Loop:** For each target distance $z = 25, 50, 100$ mm:
   - The analytic Fresnel Transfer Function $H$ is computed directly as $H = \exp(i k z) \exp(-i \pi \lambda z (FX^2 + FY^2))$.
   - The 2D FFT is applied to the aperture field. `ifftshift` is used prior to the transform to align the zero-frequency component to the matrix corners, and `fftshift` centers the output frequencies.
   - The frequency-domain field is multiplied point-by-point with the discrete transfer function $H$.
   - An inverse FFT (`ifft2`) yields the propagated complex field $U_z$ at distance $z$.
6. **Intensity & Normalization:** The intensity is calculated as $I = |U_z|^2$, normalized against its maximum value, and converted to a logarithmic dB scale ($10 \log_{10}(I_{norm} + 1e^{-15})$) to generate multi-plot visualizations.

## 6. Simulation parameters

The physical and numerical parameters used in the script are defined as follows:

- Wavelength ($\lambda$): $532$ nm (Green light)
- Aperture dimensions: Width $a = 1.0$ mm, Height $b = 0.6$ mm
- Grid size ($N$): $128 \times 128$ points\*
- Sampling interval ($dx$): $10 \, \mu$m
- Propagation distances ($z$): $25$ mm, $50$ mm, and $100$ mm

*\*Note: N = 512 is used for the plots of the Spectral Frequency Magnitude/Phase (fig 2, fig 3) and for Intensity (dB) (fig 5).*

## 7. Results

The propagation of the wave produces intensity variations that are highly dependent on the propagation distance. The Observation Plots are attached below, 3D Intensity variation with x and y is also obtained but not attached here.

![Rectangular Aperture](Rectangular_Aperture.png)  
*Figure 1: Rectangular Aperture. This image visualizes the $1.0 \times 0.6$ mm initial binary mask at $z=0$. The white region represents the fully transmissive slit ($U_0 = 1$), while the black region represents the opaque barrier ($U_0 = 0$). Its significance lies in defining the exact geometric boundary conditions that dictate the high-frequency sinc-envelope of the diffracted field.*

![Spatial-Frequency Spectrum Magnitude](Spatial_Frequency_Magnitude.png)  
*Figure 2: Spatial-Frequency Spectrum Magnitude (dB) at $z = 25$ mm, $50$ mm, and $100$ mm. This image displays the magnitude of the Fourier transform of the propagating optical field. Because the free-space Fresnel transfer function acts as a pure phase filter ($|H(f_x, f_y)| = 1$), the magnitude of the spatial-frequency spectrum remains completely invariant across all propagation distances. It clearly exhibits the characteristic orthogonal 2D sinc-function profile of the initial rectangular aperture, with the highest energy concentrated at the central zero-frequency component and higher frequencies stretching along the axes.*

![Spatial-Frequency Spectrum Phase](Spatial_Frequency_Phase.png)  
*Figure 3: Spatial-Frequency Spectrum Phase (rad) at $z = 25$ mm, $50$ mm, and $100$ mm. Unlike the magnitude, the phase of the spatial-frequency spectrum evolves dynamically as the wave propagates along $z$. This evolution is driven by the quadratic phase factor $e^{-i \pi \lambda z (f_x^2 + f_y^2)}$ of the Fresnel transfer function. The wrapping concentric ring patterns become progressively denser at higher spatial frequencies and longer propagation distances.*

![2D Linear Intensity Distribution](2D_Linear_Intensity.png)  
*Figure 4: 2D Linear Intensity Distribution at $z = 25$ mm, $50$ mm, and $100$ mm. At $z = 25$ mm, the intensity heavily tracks the rectangular geometric shadow but exhibits high-frequency interference ripples (Fresnel fringes) crowding near the edges due to near-field wave superposition. As $z$ increases to $100$ mm, the sharp fringes blur and the central beam broadens, visibly indicating the gradual shift towards the Fraunhofer diffraction regime.*

![2D Logarithmic Intensity Distribution](2D_Intensity_Log.png)  
*Figure 5: 2D Logarithmic Intensity Distribution (dB) at $z = 25$ mm, $50$ mm, and $100$ mm. By translating the linear intensity to a logarithmic scale, the lower-intensity sidelobes and higher-order diffraction patterns are highlighted. The distinct cross-shaped diffraction spikes orthogonal to the aperture edges emphasize that spatial confinement in one axis (e.g., the narrower $0.6$ mm $y$-axis) produces a correspondingly wider angular diffraction spread in that same axis.*

![1D Intensity Profiles](1D_Intensity_Profiles.png)  
*Figure 6: 1D Intensity Profiles along the horizontal ($x$) and vertical ($y$) axes. These cross-sectional slices quantitatively show the amplitude of the Fresnel ripples. At $z = 25$ mm, the rapid ringing at the edges surrounds a relatively stable flat-top center. By $z = 100$ mm, the distinct number of oscillations drastically decreases and the overall intensity redistributes outward, showcasing the smoothing effect dictated by a shrinking Fresnel number.*

## 8. Discussion

Changing the physical parameters significantly alters the diffraction pattern. The most vital parameter governing the transition is the Fresnel number $N_F = a^2 / (4 \lambda z)$.

- At $z = 25$ mm, $N_F$ is large. The pattern is heavily dominated by geometrical shadow boundaries with intense, rapid edge ripples.
- At $z = 100$ mm, $N_F$ decreases. The distinct rectangular shape begins to round off, and the ripples smooth out into broader lobes.

If the wavelength $\lambda$ were increased (e.g., to a red laser), the beam would diffract and spread more rapidly over the same distance. Conversely, a wider aperture $a$ would keep the beam collimated over a longer distance.

## 9. Validation

The computational model was validated by verifying energy conservation. In the script, the initial optical energy (`E_initial`) at the aperture is summed and compared to the final optical energy (`E_final`) at each plane $z$. Parseval's theorem dictates that the Fourier transform approach must conserve energy. The MATLAB console output explicitly verifies this, showing an energy ratio of approximately $1.000$, validating the numerical integrity of the FFT implementation. Furthermore, the number and positions of the ripples match theoretical predictions governed by Fresnel integrals.

## 10. Limitations

- **Sampling and Aliasing:** The FFT approach implies periodic boundary conditions. If the grid size $N$ is too small or $dx$ is not fine enough, higher spatial frequencies can alias, causing unphysical wrapping effects at the boundaries.
- **Scalar Theory:** The simulation relies on scalar diffraction theory, which ignores the vector nature (polarization) of light. This is perfectly valid here but breaks down for apertures smaller than the wavelength.
- **Paraxial Approximation:** The Fresnel transfer function assumes paraxial propagation (small angles). If the distance $z$ is extremely short compared to the aperture size, the full Rayleigh-Sommerfeld integral would be required instead.

## 11. Conclusion

This investigation successfully modeled the Fresnel diffraction of a $532$ nm wave through a $1.0 \times 0.6$ mm rectangular aperture using MATLAB. The transfer function approach utilizing the 2D Fast Fourier Transform proved to be highly effective. The results clearly demonstrated the complex near-field intensity ripples at shorter distances ($25$ mm) and the gradual transition towards smoother Fraunhofer-like spreading at longer distances ($100$ mm). The simulation's validity was confirmed by demonstrating strict conservation of optical energy across all tested propagation planes.
