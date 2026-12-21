# Resonance Frequencies of a Mirror Mount Stack

Finding the resonance frequencies of an optics stack consisting of a base + post + mirror mount using finite element analysis (FEA). These results will be compared against a vibrometer measurement to verify the FEA program.


## Setup

The stack, from bottom to top:

| Part | Material |	CAD File |
|---|---|---|
|Base | Aluminum 6061-T6  | Thorlabs BA2 base| 
|Post | Stainless Steel 304	| LIGO post D1400377-2 (0.75" diameter, 2.625" tall)	|
|Mount| Stainless steel 304	| Thorlabs Polaris-K1 mirror mount	|

The bottom of the base is clamped to the table, similar to how it would be bolted on a optical breadboard in a real experiment.

## Method:

1. I found the CAD files for the base, the post, and the mount. I downloaded the STEP files from Thorlabs and the LIGO DCC and checked their sizes and pieces.

- `list_parts.py`: prints the size and volume of each piece for each part

- `label_parts.py`: Highlights each piece in the overall part and labels it with a number that is used in other parts of the code. Important for polaris parts.

2. Make the post. The post is a simple cylinder, so I built it directly since there wasn't a CAD file available to download.

- `make_post.py`: makes the post as a STEP file and opens a png file of the drawing 
- `view_post.py`: draws a STEP file from three sides
(make the post)          → ![Post](post.png)


3. Build the stack. I placed the base, post and mount in the right positions and glued them together into one model.

- `view_stack.py`: draws the assembled stack

(build the stack)        → ![Stack](stack_good.png)

4. Replace the mount with a block. The real Polaris file has 30 overlapping vendor parts, and the glued model would not mesh. So I replaced the mount with a steel block that has the same volume (27,972 mm³, about 224 g) and the same center of mass as the real mount.

- `measure_mount.py`: measures the real mount's volume, mass and center of mass
- `build_stack_block.py`: builds the stack with the block, glues it, and meshes it

(replace with a block)   → ![Stack with block](stack_block.png) 

## Run the FEA. 
I used Prof Adhikari's fawkes program (speficially the function compute_eigenmodes_multimaterial) to find the vibration modes, with a different material for each part.
fawkes_stack.py: builds the mesh (3 mm max element size), runs the eigenmode solver, labels each mode, and makes the graphs

## Results 
![Frequency response](graph_frequency_response.png) 
| Modes | Frequency	  |  Motion |
|---|---|---|
|1	|   515.3 Hz  |	    sway side-to-side |
|2	|  582.9 Hz	  |  sway front-back |
|3	|   2263.8 Hz |	twist |
|4	|   3716.4 Hz |	up-down | 
|5	|   4709.6 Hz |	front-back |
|6	|   5891.6 Hz |	up-down |
|7	|   11746.2 Hz|	front-back |
|8	|   11935.4 Hz|	side-to-side |
|9	|   16630.6 Hz|	front-back |



## Frequency Response

A frequency response shows how much the mirror moves at each frequency for a given input. The resonance frequency (where the peak is) is set by the stack itself. The input only changes how tall the peak is.

### Table shaking

How much the mirror moves when the table shakes side to side. The left axis is the ratio (mirror motion ÷ table motion). The right axis converts it to nanometers, assuming the table shakes 0.1 nm at 515 Hz (a quiet lab). Only Mode 1 is included.

![Frequency response for table shaking](graph_frequency_response_tableshaking.png)

### Tap on the mount

How much the mirror moves per newton of force when the mount is tapped side to side. All the modes are added together (modal superposition): each mode is treated as a driven, damped mass on a spring, using the frequencies and mode shapes from the FEA.

![Frequency response for a tap](graph_tap_response.png)

## Expected Signal and Noise

The planned experiment is a **tap test**: tap the side of the mount and measure the ringing with the Ometron VQ-400-A-F laser vibrometer. The vibrometer only measures motion along its beam, so it has to point side to side to see the 515 Hz mode.

```
Stack → laser beam → Vibrometer → Spectrum analyzer → Laptop
```

![Frequency response and expected signal for a tap](graph_tap_signal.png)

### Expected signal (orange)

- **Tap:** 2 N of force for 1 ms, so J = 0.002 N·s (assumed light tap)
- **What the spectrum analyzer shows:** signal(f) = √(2/T) × 2πf × |H(f)| × J, where H(f) is the tap frequency response and T = 1 s is the recording time
- **Result:** the signal peaks at **515 Hz** at about **3.3 × 10⁻⁴ (m/s)/√Hz**

The orange curve has the same shape as the frequency response because a quick tap pushes on every frequency equally. The extra factor of 2πf (motion → speed, since the vibrometer measures speed) tilts it slightly.

### Expected noise (green)

The VQ-400-A-F manual isn't available online, so the noise is estimated with the **shot-noise limit**: the lowest noise any laser vibrometer can reach, set by the random arrival of photons.

δx = (λ / 4π) × √(2hν / P),  δv = 2πf × δx

- λ = 633 nm (assumed HeNe laser)
- hν = hc/λ ≈ 3.1 × 10⁻¹⁹ J (energy of one photon)
- P = 100 µW returned to the vibrometer (assumed: a <1 mW Class 2 laser, about 10% returned)

This gives δx ≈ 4 × 10⁻¹⁵ m/√Hz, or about **1.3 × 10⁻¹¹ (m/s)/√Hz at 515 Hz**. The line slopes up because a fixed motion noise turns into more speed noise at higher frequencies.

This is a **lower limit**: the real instrument will be noisier because of its electronics. But even a pessimistic noise floor of 10⁻⁶ (m/s)/√Hz would leave the 515 Hz peak about 300× above the noise.

## Simplifications 

Multiple simplifications were made in this version of the program: 

1. A block was used rather than the real mount. It has the same mass and center of mass, but not the same shape, which can impact the final resonance frequency.
2. Glued joints. Real parts are bolted, and bolted joints are less stiff, so the real frequencies are probably lower.
3. No holes in the post.
4. Mount mass is uncertain. The Thorlabs drawing claims that the mass is about 0.09 kg, but the CAD volume times steel density gives 224 g. Weighing this in real life would settle this simplification. 

