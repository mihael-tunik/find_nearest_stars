## About project
This repository contains the code for reproducing classic result from stellar kinematics: computed distances from the nearest stars to the solar system.

In experiments following datasets with rectangular coordinates and stellar velocity vectors were used:
- I/363, recent dataset (**31M stars**) from "Cartesian catalog of 30 million Gaia sources" article,
contains stars from Gaia DR3 with *well-defined* radial velocities (>92.5% of known). For this work, one need to concatenate partitions into one .csv file (and drop some columns from initial dataset, we are interested only in Gaia ID, position, velocity and distance), approximately 5Gb in size. 

## A bit of mathematics
### Simple proof
Lets choose rectangular coordinate system with center in the sun.
Stellar velocity vectors are considered constant.

Then distance to the sun from any star with position $(P, Q, R)$ and vector velocity $(A, B, C)$ 
in our linear model is given by

$$d = \sqrt{(P+A \cdot t)^2 + (Q+B \cdot t)^2 + (R+C \cdot t)^2}.$$

This equation is actually a upper branch of _hyperbola_ in $(t, d)$-coordinates, since equation
$$d^2 - (A^2 + B^2 + C^2) \cdot t^2 - 2 \cdot (A \cdot P + B \cdot Q + C \cdot R) \cdot t - (P^2 + Q^2 + R^2) = 0$$

is equivalent to

$$d^2 - (\sqrt{A^2 + B^2 + C^2} \cdot t + \frac{A \cdot P + B \cdot Q + C \cdot R}{\sqrt{A^2 + B^2 + C^2}})^2 = (P^2 + Q^2 + R^2) - \frac{(A \cdot P + B \cdot Q + C \cdot R)^2}{A^2 + B^2 + C^2}$$

by "extracting the square" trick.

Last formula also means that $d$ is minimized when 
$$t_{min} = -\frac{A \cdot P + B \cdot Q + C \cdot R}{A^2 + B^2 + C^2}.$$

> It is easy to prove (by Cauchy-Schwarz inequality) that $(P^2 + Q^2 + R^2) - \frac{(A \cdot P + B \cdot Q + C \cdot R)^2}{A^2 + B^2 + C^2}$ is non-negative and verify that our formula for distance is always upper branch of hyperbola for non-zero velocity in general case when sun does not meet with other star on trajectory.

### General case
In general case squared distance for pair of stars with positions $\bar{p}_t, \bar{q}_t$ 
and velocities $\bar{v}_p, \bar{v}_q$ at the moment $t$ is given by:

$$d^2 = {\text{||}\bar{p}_t - \bar{q}_t\text{||}}^2,$$

where $\bar{p}_t = \bar{p}_0 + \bar{v}_p \cdot t$ and $\bar{q}_t = \bar{q}_0 + \bar{v}_q \cdot t$.
Then it is easy to rewrite expression for $d^2$ in terms of relative position and speed: 

$$ d^2 = \text{||}{(\bar{p}_0 - \bar{q}_0) + (\bar{v}_p - \bar{v}_q) \cdot t \text{||}}^2 = \text{||}{\bar{p}_{rel} + \bar{v}_{rel} \cdot t \text{||}}^2.$$

This expression reminds the case from previous paragraph. 
The derivative

$$({\text{||} \bar{p}_{rel} + \bar{v}_{rel} \cdot t \text{||}}^2)' = 2 \cdot ({\text{||} \bar{v}_{rel} \text{||} }^2 \cdot t + \langle \bar{p}_{rel}, \bar{v}_{rel} \rangle) $$

is equal zero when 

$$t = -\frac{\langle \bar{p}_{rel}, \bar{v}_{rel} \rangle}{{\text{||} \bar{v}_{rel} \text{||}}^2}$$

and that perfectly coincides with initial proof.

Given star *positions* and *velocities*, let's use this expression for testing.

## Example
Run (details are in the code):
```
python3 run_experiment.py
```
One can also use this code for any dataset with computed rectangular coordinates and velocities.

## How to use in code
With a little preparation project code will work with any offered dataset.
In function 
```python
def find(star_table, upper_bound=5.0):
    ...
```
input pandas dataframe should have columns: **x, y, z, vx, vy, vz** for computations and **proper** column with star identifiers (for example, GL, HIP, Gaia ID, 2MASS or common name). You can choose any type of data to identify the star or even mix different types in one column, however it should contain one necessary row for Sun with zero coordinates and velocities.

| proper         | x   | y  | z  | vx  | vy  | vz  |
| -------        | ----|----|----|---- |---- |---- |
|   Sun          | 0   | 0  | 0  | 0   | 0   | 0   |
|Gliese 445      | ... |    |    |     |     |     |
|2MASS J2146+3813| ... |    |    |     |     |     |

And units inside _star\_table_ dataframe should be translated to _light years_ for coordinates and _light years per century_ for velocities

Use it in your code as follows:
```python
stars = find(stars_table, upper_bound) 
draw_interval(stars, t_start, t_end, label, ...) # time should be in thousands of years
```
This will print stars with $t_{min}, d_{min}$ and draw a picture with distances.

## How to restore velocity vectors
If $(\alpha, \delta, \pi)$ data was given and proper motions $\mu_{\delta}, \mu_{\alpha^*}$ with radial velocity $v_r$ was measured, then velocity vector in Galactic coordinate system can be computed as follows (see *mini_star_lib.py* for details):
```python
def get_uvw(star_info):
    alpha = star_info['RAdeg'] * (np.pi / 180)
    delta, omega = star_info['DEdeg'] * (np.pi / 180), star_info['Plx']
    mu_a, mu_d, vr  = star_info['pmRA'], star_info['pmDE'], star_info['RV']
    
    v = [speed_to_kms * mu_a / omega, speed_to_kms * mu_d / omega, vr ]
    A_G_t = np.array(N_B) @ np.array(X_0)
    A = [[-np.sin(alpha), -np.sin(delta)*np.cos(alpha)  , np.cos(delta)*np.cos(alpha) ],
         [np.cos(alpha) , -np.sin(delta)*np.sin(alpha)  , np.cos(delta)*np.sin(alpha) ],
         [0             ,  np.cos(delta)                , np.sin(delta)               ]]
    return A_G_t @ np.array(A) @ np.array(v)
```
The main problem is that RV is often missed together with vector velocity.
That means dataset should be patched with RV values in order to get more stars for our experiment.
In experiment, data from "Survey of surveys I" (11 541 195 stars) and dataset (4 813 stars) with averaged $v_r$ from "Gaia DR2 radial velocity standard stars catalog" was used.

## Results (I/363 data, Gaia DR3 with known radial velocities)
<img src="pics/nearest_stars_GAIA_DR3_test.svg" alt="drawing" width="100%"/>

For augmented version of this dataset this program had found 264 stars with minimum achieved distances $\rho \leq 5.0$ light years.

## More features
With this code it is possible to compute similar trajectories for any star with known position and velocity.
```python
def GAIA_DR3_experiment_with_patch(path_to_GAIA, central_star_name='Sun'):
```
List of available options is stored in dictionary *Gaia_EDR3_ID_to_common* from *mini_star_lib.py*.

<img src="pics/nearest_stars_GAIA_DR3_Gliese_445.svg" alt="drawing" width="100%"/>
<img src="pics/nearest_stars_GAIA_DR3_Ross_248.svg" alt="drawing" width="100%"/>
