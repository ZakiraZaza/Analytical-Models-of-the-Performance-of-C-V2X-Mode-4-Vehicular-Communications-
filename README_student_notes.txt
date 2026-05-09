CV2X student code with analytical + simulation curves

Run CV2X_reproduce_main.m.
The code will ask you to select the official C-V2X GitHub folder.
It only uses the simulations/*.fig files from that folder to plot solid simulation curves.

Analytical curves are calculated with our own helper functions:
- my_calculate_cv2x_metrics.m
- my_common_errors.m
- my_step2_collision.m
- my_step3_collision.m
- my_pathloss_shadowing.m
- my_sinr_distribution.m
- my_bler_from_lut.m

What is taken from the paper/GitHub:
- equations from the paper are implemented in the helper functions
- BLER vs SNR LUT values are included in my_bler_from_lut.m
- simulation curves are read from the authors pre-generated .fig files

The code does not call CV2XMode4.m and does not save figures automatically.
