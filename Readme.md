# Wi-Fi CSI Human Motion Sensing with Two ESP32 Boards

Experimental Wi-Fi sensing using 40 MHz CSI measurements from two
low-cost ESP32 boards. The MATLAB implementation includes full-band
phase synchronization, range processing, clutter removal and Doppler
analysis.

**Supervisor:** Prof. François Horlin

## Measurements

- Empty room: no moving person.
- Walking: a person walks across the line of sight in the same room.

## Run

1. Run "ESP32_Coherent_WiFi_CSI_Sensing.m".
2. Select the empty-room CSV first, followed by the walking CSV.

## Results

- All valid CSI packets are synchronized and processed.
  For visualization purposes, only 30 evenly spaced packets
  are shown in the phase synchronization plot.
- Phase RMS reduced from 1.78 to 0.44 rad for the empty-room recording.
- Clutter removal suppressed approximately 98.8% of the channel
  power in the empty room and 95.8% during walking.
- The residual energy fraction during human motion was approximately
  3.6 times that of the empty room.

![Synchronization](Figures/Walking_Room_synchronization.png)

![Fit comparison](Figures/Same_reference_fit_comparison.png)

![Clutter removal](Figures/Range_time_before_after_ECA.png)

![Micro-Doppler](Figures/Micro_Doppler_spectrogram.png)

## Limitations

- Separate half-band fits achieved lower phase residuals, but a common
  fit was used to maintain a consistent full-band phase reference.
- A curved phase residual remains after synchronization.
- The 40 MHz bandwidth, packet loss and bistatic geometry limit
  accurate range and target velocity estimation.
- All signal processing was performed offline in MATLAB.

## Reference

Processing methodology based on François Horlin et al.

https://doi.org/10.21203/rs.3.rs-10080184/v1
