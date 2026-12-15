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



## Simplifications 

Multiple simplifications were made in this version of the program: 

1. A block was used rather than the real mount. It has the same mass and center of mass, but not the same shape, which can impact the final resonance frequency.
2. Glued joints. Real parts are bolted, and bolted joints are less stiff, so the real frequencies are probably lower.
3. No holes in the post.
4. Mount mass is uncertain. The Thorlabs drawing claims that the mass is about 0.09 kg, but the CAD volume times steel density gives 224 g. Weighing this in real life would settle this simplification. 