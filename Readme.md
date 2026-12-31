# Wi-Fi CSI Human Motion Sensing with Two ESP32 Boards

MATLAB processing of 40 MHz CSI: phase synchronization, range processing,
clutter removal and Doppler analysis. Supervisor: Prof. Francois Horlin.

In empty room, only static objects are there.
In walking object, a person is moving across line of sight in same room.

## Run
1. Run "ESP32_Coherent_WiFi_CSI_Sensing.m".
2. Select the empty-room CSV first, then the walking CSV from recoding folder.

## Results
- About 95% of static channel power suppressed.
- 3.6x higher residual dynamic power during human motion.

![Synchronization](Figures/Walking_Room_synchronization.png)
![Fit comparison](Figures/Same_reference_fit_comparison.png)
![Clutter removal](Figures/Range_time_before_after_ECA.png)
![Micro-Doppler](Figures/Micro_Doppler_spectrogram.png)

## Limitations
- Two separate half-band fits give lower RMS than the common fit used here.
- A curved phase residual remains after synchronization.
- 40 MHz bandwidth, packet loss and bistatic geometry limit range and velocity estimates.