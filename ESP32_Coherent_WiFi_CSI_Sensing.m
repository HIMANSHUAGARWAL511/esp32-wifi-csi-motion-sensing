%% ESP32 Wi-Fi CSI sensing

clearvars -except csvFiles; clc; close all;

%% Settings
Q = 128; B = 40e6;
Ts = 1/B; df = B/Q;
q = -Q/2:Q/2-1;
LO = q >= -58 & q <= -2;
HI = q >= 2 & q <= 58;
USED = LO | HI;
fc = 2.452e9; % assumes primary channel 11, secondary below
c0 = 3e8;
lambda = c0/fc;
velocityScale = lambda/2;
Nlos = 5; % LOS window length
nShow = 30; qShow = 20;

if ~exist('csvFiles', 'var') || isempty(csvFiles)
    [ef, ed] = uigetfile('*.csv', 'FIRST: Select EMPTY ROOM CSV');
    if isequal(ef, 0)
        return;
    end
    [wf, wd] = uigetfile('*.csv', 'SECOND: Select WALKING PERSON CSV');
    if isequal(wf, 0)
        return;
    end
    csvFiles = {fullfile(ed, ef), fullfile(wd, wf)};
end

labels = {'Empty room', 'Walking person'};
outDir = fullfile(pwd, 'FullBand_Hamming__Figures');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

%% 1. Load recordings
fprintf('\n================ PART 1: CSI ACQUISITION ================\n');


fprintf('Nominal carrier %.3f GHz (assuming secondary below), bandwidth %.0f MHz\n', fc/1e9, B/1e6);
fprintf('Subcarrier spacing %.1f kHz; wavelength %.1f cm; nominal c/B = %.1f m\n', df/1e3, 100*c0/fc, c0/B);


for k = 1:2
    D(k) = loadEsp32Csv(csvFiles{k}); %#ok<SAGROW>
    d = D(k);
    gaps = diff(d.t);
    fprintf('\n--- %s: %s\n', labels{k}, d.file);
    fprintf('Retained HT40 packets: %d over %.2f s\n', d.N, d.t(end));
    if d.N>1 && d.t(end)>0
        fprintf('Observed packet interval rate: %.1f packets/s\n', (d.N-1)/d.t(end));
        fprintf('Packet gaps: median %.1f ms, max %.1f ms\n', 1e3*median(gaps), 1e3*max(gaps));
    end
    if all(isfinite(d.seq)) && all(diff(d.seq)>0) && all(d.seq == round(d.seq))
        seqSpan = d.seq(end)-d.seq(1)+1;
        fprintf('Retained packet deficit from sequence span: %.1f %% (includes filtered rows)\n', 100*(1-d.N/seqSpan));
    else
        fprintf('Sequence deficit not reported: sequence reset, duplicate, wrap or invalid value.\n');
    end
    fprintf('RSSI: mean %.1f dBm (std %.2f dB), median noise floor %.1f dBm\n', mean(d.rssi), std(d.rssi), median(d.noise));
end

%% Figure 1: packet timing and RSSI

figure('Name', '1 - Packet timing and RSSI', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    d = D(k);
    subplot(2, 2, k); histogram(1e3*diff(d.t), 'BinWidth', 2); grid on;
    xlabel('Gap between received packets (ms)'); ylabel('Count'); title([labels{k} ': packet gaps']);
    subplot(2, 2, k+2); plot(d.t, d.rssi, '.'); grid on; xlabel('Time (s)'); ylabel('RSSI (dBm)');
    title([labels{k} ': received power']);
end
savePng(outDir, 'Fig1_packet_timing_RSSI');

%% Figure 2: single packet amplitude and wrapped phase

for k = 1:2
    Hf = fftshift(D(k).H, 2);
    i0 = 1;
    figure('Name', ['2 - One CSI packet: ' labels{k}], 'Color', 'w', 'Units', 'pixels');
    subplot(2, 1, 1); stem(q, abs(Hf(i0, :)), 'filled', 'MarkerSize', 3); grid on; xlabel('Subcarrier index q');
    ylabel('|H[q]| (CSI units)'); title([labels{k} ': first retained packet, raw amplitude']);
    subplot(2, 1, 2); plot(q(LO), angle(Hf(i0, LO)), 'bo-', q(HI), angle(Hf(i0, HI)), 'ro-', 'MarkerSize', 3);
    grid on; xlabel('Subcarrier index q'); ylabel('Wrapped phase (rad)'); ylim([-pi pi]);
    legend('Lower half', 'Upper half', 'Location', 'best');
    title('Raw phase (halves colored for visualization only)');
    savePng(outDir, sprintf('Fig2%c_one_packet_amplitude_phase', 'a'+k-1));
end

%% Figure 3: amplitude heatmap

figure('Name', '3 - Raw CSI amplitude over time', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    d = D(k);
    Araw = abs(fftshift(d.H, 2));
    Araw(:, ~USED) = 0;
    subplot(2, 1, k);
    if d.N>1 && all(diff(d.t)>0)
        surface(d.t.', q(:), Araw.', 'EdgeColor', 'none', 'FaceColor', 'flat'); view(2); axis tight;
    else
        imagesc(1:d.N, q, Araw.');
    end
    axis xy; colorbar; caxis([0 60]);
    if d.N>1 && all(diff(d.t)>0)
        xlabel('Time (s)');
    else
        xlabel('Packet index');
    end
    ylabel('Subcarrier index q'); title([labels{k} ': raw |H[q]| (fixed color scale 0-60)']);
end
savePng(outDir, 'Fig3_amplitude_heatmap');

%% Figure 4: raw phase of one subcarrier

figure('Name', '4 - Raw phase over packets', 'Color', 'w', 'Units', 'pixels');
col = find(q == qShow, 1);
for k = 1:2
    Hf = fftshift(D(k).H, 2);
    subplot(1, 2, k); plot(D(k).t, angle(Hf(:, col)), '.'); grid on; ylim([-pi pi]); xlabel('Time (s)');
    ylabel('Wrapped phase (rad)'); title(sprintf('%s: raw phase at q = %d', labels{k}, qShow));
end
savePng(outDir, 'Fig4_raw_phase_random');

%% 2. Full-band phase synchronization

fprintf('\n================ PART 2: FULL-BAND SYNCHRONIZATION ================\n');
for k = 1:2
    S(k) = syncFullBand(D(k).H, q, USED, Nlos, df); %#ok<SAGROW>
    assert(any(S(k).valid), 'No synchronized packets: %s', labels{k});
    % Compare the phase fits on the same reference.
    C(k) = compareFits(S(k), q, LO, HI, USED); %#ok<SAGROW>
    s = S(k);
    good = s.valid;
    jump = angle(exp(1i*diff(s.offset(good))));
    
    fprintf('\n--- %s: %d/%d synchronized\n', labels{k}, nnz(good), D(k).N);
    fprintf('Wrapped adjacent offset jump std: %.3f rad (uniform benchmark %.3f)\n', std(jump), pi/sqrt(3));
    fprintf('Slope mean %.5f, std %.5f rad/subcarrier\n', mean(s.slope(good)), std(s.slope(good)));
    fprintf('Median LOS-reference gain %.3f; mean full-band unwrapped residual %.4f rad\n', median(s.gain(good)), mean(s.resid(good)));
    fprintf('Mean wrapped RMS on upper half: lower-only %.4f, common %.4f, two fits %.4f rad\n', mean(C(k).rmsLowerOnlyHi(good)), mean(C(k).rmsFullHi(good)), mean(C(k).rmsSeparateHi(good)));
    fprintf('Mean wrapped RMS on all bins: lower-only %.4f, common %.4f, two fits %.4f rad\n', mean(C(k).rmsLowerOnly(good)), mean(C(k).rmsFull(good)), mean(C(k).rmsSeparate(good)));
    
    j = C(k).offsetDiff(good);
    fprintf('Diagnostic fitted inter-half intercept difference: circular mean %.3f rad\n', angle(mean(exp(1i*j))));
end

%% Figure 5: before/after reference phase across subcarriers

for k = 1:2
    s = S(k);
    ids = find(s.valid);
    pick = ids(round(linspace(1, numel(ids), min(nShow, numel(ids)))));
    
    figure('Name', ['5 - Full-band reference phase: ' labels{k}], 'Color', 'w', 'Units', 'pixels');
    subplot(2, 1, 1); plot(q(LO), s.phaseBefore(pick, LO).', 'b'); hold on;
    plot(q(HI), s.phaseBefore(pick, HI).', 'r'); grid on; xlabel('Subcarrier index q');
    ylabel('Unwrapped reference phase (rad)');
    
    title(sprintf('%s: BEFORE, %d packets (blue lower, red upper)', labels{k}, numel(pick)));
    subplot(2, 1, 2); plot(q(LO), s.phaseAfter(pick, LO).', 'b'); hold on;
    plot(q(HI), s.phaseAfter(pick, HI).', 'r'); yline(0, 'k--'); grid on; xlabel('Subcarrier index q');
    ylabel('Residual reference phase (rad)'); title('AFTER: one common full-band phase line removed; no clipping');
    savePng(outDir, sprintf('Fig5%c_sync_before_after', 'a'+k-1));
end

%% Figure 6: common offset and slope over time

figure('Name', '6 - Full-band offset and slope', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    subplot(2, 2, k); plot(D(k).t, S(k).offset, 'b.'); grid on; ylim([-pi pi]); xlabel('Time (s)');
    ylabel('Phase offset (rad)'); title([labels{k} ': common offset']);
    subplot(2, 2, k+2); plot(D(k).t, S(k).slope, 'b.'); grid on; xlabel('Time (s)');
    ylabel('Slope (rad/subcarrier)'); title([labels{k} ': common slope']);
end
savePng(outDir, 'Fig6_offset_slope_over_time');

%% Figure 7: fit comparison

% Compare common and separate phase fits using wrapped phase RMS.
figure('Name', '7 - Fair phase-model comparison', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    t = D(k).t;
    a = C(k);
    subplot(2, 2, k);plot(t, a.rmsFullHi, 'b.');hold on;
    plot(t, a.rmsSeparateHi, 'g.'); grid on; xlabel('Time (s)'); ylabel('Wrapped phase RMS (rad)');
    title([labels{k} ': upper-half error']);
    legend('Common full-band fit', 'Two separate fits', 'Location', 'best');
    subplot(2, 2, k+2);  plot(t, a.rmsFull, 'b.');hold on;
    plot(t, a.rmsSeparate, 'g.'); grid on; xlabel('Time (s)'); ylabel('Wrapped phase RMS (rad)');
    title([labels{k} ': all active bins']);
    legend('Common full-band fit', 'Two separate fits', 'Location', 'best');
end
savePng(outDir, 'Fig7_same_reference_fit_comparison');

%% Figure 8: full-band synchronization estimates

for k = 1:2
    s = S(k);
    t = D(k).t;
    figure('Name', ['8 - Synchronization estimates: ' labels{k}], 'Color', 'w', 'Units', 'pixels');
    subplot(2, 2, 1); plot(t, s.offset, '.'); grid on; ylim([-pi pi]); xlabel('Time (s)');
    ylabel('Phase offset (rad)'); title([labels{k} ': offset']);
    subplot(2, 2, 2); plot(t, s.slope, '.'); grid on; xlabel('Time (s)'); ylabel('Slope (rad/subcarrier)');
    title('Common slope');
    subplot(2, 2, 3); plot(t, s.delay/Ts, '.'); grid on; xlabel('Time (s)');
    ylabel('Estimated reference delay (samples)'); title('Delay derived from slope');
    subplot(2, 2, 4); plot(t, s.gain, '.'); grid on; xlabel('Time (s)');
    ylabel('Estimated LOS-reference amplitude'); title('Mean reference amplitude');
    savePng(outDir, sprintf('Fig8%c_fullband_estimates', 'a'+k-1));
end

%% Figure 9: residual and dominant CIR tap vs time

figure('Name', '9 - Reference fit residual and tap', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    s = S(k);
    t = D(k).t;
    subplot(2, 2, k); plot(t, s.resid, '.'); grid on; xlabel('Time (s)'); ylabel('Unwrapped RMS (rad)');
    title([labels{k} ': reference fit residual']);
    subplot(2, 2, k+2); plot(t, mod(s.dom-1+Q/2, Q)-Q/2, '.'); grid on; xlabel('Time (s)');
    ylabel('Dominant circular tap (samples)'); title([labels{k} ': selected peak']);
end
savePng(outDir, 'Fig9_residual_and_dominant_tap');

%% Figure 10: verify IFFT, LOS window, phase fit, gain for one actual packet

for k = 1:2
    s = S(k);
    ids = find(s.valid);
    i0 = ids(round(numel(ids)/2));
    Xall = fftshift(D(k).H, 2);
    X = Xall(i0, :);
    X(~USED) = 0;
    cir = ifft(ifftshift(X));
    dom = s.dom(i0);
    r = (Nlos-1)/2;
    near = mod(dom-1+(-r:r), Q)+1;
    losCir = complex(zeros(1, Q));
    losCir(near) = cir(near);
    losF = fftshift(fft(losCir));
    p = s.phaseBefore(i0, USED);
    model = p-s.phaseAfter(i0, USED);
    refSync = losF(USED).*exp(-1i*model)/s.gain(i0);
   
    % Center the CIR plot on its strongest tap.
    shift = Q/2+1-dom;
    xTap = -Q/2:Q/2-1;
   
    figure('Name', ['10 - Individual packet verification: ' labels{k}], 'Color', 'w', 'Units', 'pixels');
   
    subplot(2, 2, 1); stem(xTap, abs(circshift(cir, [0 shift])), 'MarkerSize', 3); hold on;
    stem(xTap, abs(circshift(losCir, [0 shift])), 'r', 'filled', 'MarkerSize', 3); grid on;
    xlabel('Tap relative to selected peak (samples)'); ylabel('|CIR|'); title('IFFT and retained LOS window');
    legend('Full CIR', 'Retained taps', 'Location', 'best');
    
    subplot(2, 2, 2); plot(q(USED), p, 'b.'); hold on; plot(q(USED), model, 'r-'); grid on; xlabel('Subcarrier q');
    ylabel('Phase (rad)'); title('Unwrapped reference and fitted line');
    legend('Reference', 'Full-band fit', 'Location', 'best');
   
    subplot(2, 2, 3); plot(q(USED), abs(X(USED)), 'b.', q(USED), abs(losF(USED)), 'r.'); hold on;
    yline(s.gain(i0), 'k--'); grid on; xlabel('Subcarrier q'); ylabel('Magnitude (CSI units)');
    title('Raw CSI, extracted reference and gain');
    legend('Raw CSI', 'LOS candidate', 'Reference mean', 'Location', 'best');
    
    subplot(2, 2, 4); plot(q(USED), abs(refSync), 'b.'); hold on; yline(1, 'k--'); grid on; xlabel('Subcarrier q');
    ylabel('Normalized reference magnitude');
    title(sprintf('Reference after normalization (mean %.3f)', mean(abs(refSync))));
    sgtitle(sprintf('%s: packet %d, t = %.3f s', labels{k}, i0, D(k).t(i0)));
    savePng(outDir, sprintf('Fig10%c_single_packet_verification', 'a'+k-1));
end

%% Figure 11: raw vs synchronized ORIGINAL CSI on one subcarrier
% Compare the raw and synchronized CSI.
figure('Name', '11 - Raw vs synchronized original CSI', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    t = D(k).t;
    Hf = fftshift(D(k).H, 2);
    s = S(k);
    
    subplot(2, 2, k); plot(t, angle(Hf(:, col)), '.'); grid on; ylim([-pi pi]); xlabel('Time (s)');
    ylabel('Raw phase (rad)'); title(sprintf('%s: raw q=%d', labels{k}, qShow));
   
    subplot(2, 2, k+2); plot(t, angle(s.Hsync(:, col)), '.'); grid on; ylim([-pi pi]); xlabel('Time (s)');
    ylabel('Synchronized phase (rad)'); title(sprintf('%s: synchronized q=%d', labels{k}, qShow));
end
savePng(outDir, 'Fig11_raw_vs_sync_original_CSI');

%% Save full-band synchronized CSI

Hsync_empty = S(1).Hsync(S(1).valid, :);
t_empty = D(1).t(S(1).valid);
Hsync_walk = S(2).Hsync(S(2).valid, :);
t_walk = D(2).t(S(2).valid);

save(fullfile(outDir, 'ESP32_sync_fullband.mat'), 'Hsync_empty', 't_empty', ...
    'Hsync_walk', 't_walk', 'q', 'LO', 'HI', 'USED', 'Nlos', 'S', 'D', 'C', 'B', 'Ts', 'df');
fprintf('\nSaved full-band CSI, diagnostics and PNG figures in:\n%s\n', outDir);

%% 3. Range processing
% Hamming window and IFFT of the synchronized full-band CSI.
% Signed delay bins give bistatic excess path c*tau; negative bins are circular.

fprintf('\n================ PART 3: RANGE PROCESSING ================\n');
n = -Q/2:Q/2-1;
tau_ns = n*Ts*1e9;
range_m = c0*n*Ts;
% Plot the bins near the reference path.
rangeView = abs(n) <= 8;
wFast = 0.54 - 0.46*cos(2*pi*(0:Q-1)/(Q-1)); % symmetric Hamming, centered frequency order
R = struct([]);
for k = 1:2
    good = S(k).valid;
    R(k).t = D(k).t(good);
    R(k).packetIndex = find(good);
    R(k).H = S(k).Hsync(good, :);
    assert(all(isfinite(R(k).H(:))), 'Non-finite synchronized CSI.');
    % IFFT across subcarriers (Eq. 6).
    R(k).hRect = ifft(ifftshift(R(k).H, 2), [], 2); % unwindowed reference only
    R(k).Hwindowed = R(k).H .* wFast;
    R(k).h = ifft(ifftshift(R(k).Hwindowed, 2), [], 2); % natural IFFT order, zero delay first
    R(k).hCentered = fftshift(R(k).h, 2); % signed delay for display only
    Xraw = fftshift(D(k).H(good, :), 2);
    Xraw(:, ~USED) = 0;
    
    % Apply gain scaling to the raw CSI for comparison.
    Xraw = Xraw ./ S(k).gain(good);
    R(k).hRawCentered = fftshift(ifft(ifftshift(Xraw .* wFast, 2), [], 2), 2);
    R(k).power = mean(abs(R(k).hCentered).^2, 1);
    [~, idx] = max(abs(R(k).hCentered), [], 2);
    R(k).peakBin = n(idx).';
    R(k).peakBin = R(k).peakBin(:);
    % Check FFT/IFFT consistency.
    Hback = fftshift(fft(R(k).h, [], 2), 2);
    R(k).roundTripError = norm(Hback-R(k).Hwindowed, 'fro')/max(norm(R(k).Hwindowed, 'fro'), eps);
    fprintf('\n--- %s ---\n', labels{k});
    fprintf('CIR: %d packets x %d delay bins; nominal bin spacing %.2f ns = %.2f m\n', size(R(k).h, 1), Q, Ts*1e9, c0*Ts);
    fprintf('Strongest CIR tap at zero delay: %.1f %% of packets\n', 100*mean(R(k).peakBin == 0));
    fprintf('Relative FFT/IFFT round-trip error: %.3e\n', R(k).roundTripError);
end

% Ideal LOS response with the actual subcarrier mask.
maskPSFRect = fftshift(ifft(ifftshift(double(USED))));
maskPSF = fftshift(ifft(ifftshift(double(USED).*wFast)));
fprintf('Ideal LOS peak: rectangular %.5f; Hamming %.5f (= sum of active weights / Q)\n', abs(maskPSFRect(n == 0)), abs(maskPSF(n == 0)));
fprintf('Nominal c/B = %.2f m; missing bins and multipath limit actual resolution.\n', c0/B);

%% Figure 12: individual range profiles and average range power before/after sync

figure('Name', '12 - Hamming-windowed range profiles', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    a = R(k);
    i0 = round(size(a.h, 1)/2);
    subplot(2, 2, k); plot(range_m, abs(a.hRawCentered(i0, :)), 'bo-', 'MarkerSize', 3); hold on;
    plot(range_m, abs(a.hCentered(i0, :)), 'r.-'); xline(0, 'k:'); grid on;
    xlim([range_m(find(rangeView, 1)) range_m(find(rangeView, 1, 'last'))]);
    xlabel('Signed excess-path delay x c (m)'); ylabel('CIR magnitude');
    title(sprintf('%s: packet %d', labels{k}, a.packetIndex(i0)));
    legend('Raw (gain scaled only)', 'Synchronized', 'Location', 'best');
    subplot(2, 2, k+2);
    plot(range_m, 10*log10(max(mean(abs(a.hRawCentered).^2, 1), 1e-12)), 'bo-', 'MarkerSize', 3); hold on;
    plot(range_m, 10*log10(max(a.power, 1e-12)), 'r.-'); grid on; xline(0, 'k:');
    xlim([min(range_m(rangeView)) max(range_m(rangeView))]); xlabel('Signed excess-path delay x c (m)');
    ylabel('Mean power (dB re 1)'); title([labels{k} ': average range power']);
    legend('Raw (gain scaled only)', 'Synchronized', 'Location', 'best');
end
savePng(outDir, 'Fig12_range_profiles');

%% Figure 13: range-time maps, same dB scale across recordings

refPeak = max([abs(R(1).hCentered(:));abs(R(2).hCentered(:))]);
rangeCL = [20*log10(max(refPeak, 1e-12))-60, 20*log10(max(refPeak, 1e-12))];
figure('Name', '13 - Hamming-windowed synchronized range-time maps', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    subplot(2, 1, k); plotRangeMap(R(k).t, range_m(rangeView), R(k).hCentered(:, rangeView), rangeCL);
    title([labels{k} ': synchronized CIR (before clutter removal)']);
end
savePng(outDir, 'Fig13_range_time_before_clutter');

%% Figure 14: masked ideal LOS and measured coherent mean CIR (range diagnostic)

figure('Name', '14 - Range point-spread reference', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    subplot(1, 2, k); plot(range_m, abs(maskPSF), 'k--o', 'MarkerSize', 3); hold on;
    plot(range_m, abs(maskPSFRect), 'Color', [0.5 0.5 0.5], 'LineStyle', ':');
    plot(range_m, abs(mean(R(k).hCentered, 1)), 'b.-'); grid on;
    xlim([min(range_m(rangeView)) max(range_m(rangeView))]); xlabel('Signed excess-path delay x c (m)');
    ylabel('CIR magnitude'); title([labels{k} ': masked LOS vs mean CIR']);
    legend('Ideal masked Hamming LOS', 'Ideal masked rectangular LOS', 'Measured coherent mean', 'Location', 'best');
end
savePng(outDir, 'Fig14_masked_LOS_reference');

%% 4. Clutter removal (Horlin, Sec. 3.3, Equations (10)-(17))
% Simplified ECA: subtract the per-recording complex mean at each delay bin.
fprintf('\n================ PART 4: CLUTTER REMOVAL ================\n');
E = struct([]);
for k = 1:2
    a = R(k);
    assert(size(a.h, 1) >= 2, 'Clutter removal needs at least two valid packets: %s', labels{k});
    E(k).hStatic = mean(a.h, 1); % 1 x Q, complex static CIR
    E(k).hDynamic = a.h - E(k).hStatic; % P x Q, residual CIR (natural order)
    E(k).hDynamicCentered = fftshift(E(k).hDynamic, 2);
    E(k).hStaticCentered = fftshift(E(k).hStatic, 2);
    % Check frequency-domain subtraction (Eq. 17).
    E(k).Hstatic = mean(a.Hwindowed, 1);
    E(k).Hdynamic = a.Hwindowed - E(k).Hstatic; % tapered CFR matches windowed CIR
    E(k).HdynamicUntapered = a.H - mean(a.H, 1);
    hAlt = ifft(ifftshift(E(k).Hdynamic, 2), [], 2);
    E(k).equivalenceError = norm(hAlt-E(k).hDynamic, 'fro')/max(norm(a.h, 'fro'), eps);
    E(k).zeroMeanError = max(abs(mean(E(k).hDynamic, 1)));
    E(k).powerBefore = mean(abs(a.hCentered).^2, 1);
    E(k).powerAfter = mean(abs(E(k).hDynamicCentered).^2, 1);
    E(k).powerStatic = abs(E(k).hStaticCentered).^2;
    E(k).powerIdentityError = max(abs(E(k).powerBefore-E(k).powerStatic-E(k).powerAfter));
    E(k).packetEnergyBefore = sum(abs(a.h).^2, 2);
    E(k).packetEnergyAfter = sum(abs(E(k).hDynamic).^2, 2);
    E(k).retainedEnergyFraction = sum(E(k).packetEnergyAfter)/max(sum(E(k).packetEnergyBefore), eps);
    fprintf('\n--- %s ---\n', labels{k});
    fprintf('Static mean subtraction, %d packets\n', size(a.h, 1));
    fprintf('Max residual complex mean magnitude: %.3e\n', E(k).zeroMeanError);
    fprintf('CFR-first vs CIR-first relative difference: %.3e\n', E(k).equivalenceError);
    fprintf('Power decomposition max absolute error: %.3e\n', E(k).powerIdentityError);
    fprintf('Residual energy fraction: %.3f %% (%.2f dB relative to before)\n', 100*E(k).retainedEnergyFraction, 10*log10(max(E(k).retainedEnergyFraction, realmin)));
end

%% Figure 15: estimated static component and residual coherent mean
figure('Name', '15 - Static estimate and residual mean', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    e = E(k);
    subplot(2, 2, k); plot(range_m, real(e.hStaticCentered), 'b.-', range_m, imag(e.hStaticCentered), 'r.-');
    grid on; xlim([min(range_m(rangeView)) max(range_m(rangeView))]); xlabel('Signed excess-path delay x c (m)');
    ylabel('Complex CIR component'); title([labels{k} ': static estimate']);
    legend('Real', 'Imaginary', 'Location', 'best');
    subplot(2, 2, k+2); plot(range_m, abs(mean(e.hDynamicCentered, 1)), 'b.-'); grid on;
    xlabel('Signed excess-path delay x c (m)'); ylabel('|Mean residual CIR|');
    title('Residual mean (numerical zero by construction)');
end
savePng(outDir, 'Fig15_static_estimate_residual_mean');

%% Figure 16: clutter removal range-time maps (identical scale before/after)
figure('Name', '16 - Clutter removal range-time comparison', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    subplot(2, 2, k); plotRangeMap(R(k).t, range_m(rangeView), R(k).hCentered(:, rangeView), rangeCL);
    title([labels{k} ': before ECA']);
    subplot(2, 2, k+2); plotRangeMap(R(k).t, range_m(rangeView), E(k).hDynamicCentered(:, rangeView), rangeCL);
    title([labels{k} ': after ECA']);
end
savePng(outDir, 'Fig16_range_time_before_after_ECA');

%% Figure 17: mean range power decomposition before/after clutter removal
figure('Name', '17 - Range power and clutter reduction', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    e = E(k);
    subplot(1, 2, k); plot(range_m, 10*log10(max(e.powerBefore, 1e-12)), 'k.-'); hold on;
    plot(range_m, 10*log10(max(e.powerStatic, 1e-12)), 'b--');
    plot(range_m, 10*log10(max(e.powerAfter, 1e-12)), 'r.-'); grid on;
    xlim([min(range_m(rangeView)) max(range_m(rangeView))]); xlabel('Signed excess-path delay x c (m)');
    ylabel('Mean power (dB re 1)'); title([labels{k} ': before / static / residual']);
    legend('Before ECA', 'Static estimate', 'After ECA', 'Location', 'best');
end
savePng(outDir, 'Fig17_range_power_before_after_ECA');

%% Figure 18: residual energy over time and complex frequency-domain mean
figure('Name', '18 - Residual energy and CFR verification', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    e = E(k);
    subplot(2, 2, k); plot(R(k).t, 10*log10(max(e.packetEnergyBefore, 1e-12)), 'k.'); hold on;
    plot(R(k).t, 10*log10(max(e.packetEnergyAfter, 1e-12)), 'r.'); grid on; xlabel('Time (s)');
    ylabel('Sum of delay-bin power (dB re 1)'); title([labels{k} ': per-packet energy']);
    legend('Before ECA', 'After ECA', 'Location', 'best');
    subplot(2, 2, k+2); plot(q(USED), abs(e.Hstatic(USED)), 'b.-'); hold on;
    plot(q(USED), abs(mean(e.Hdynamic(:, USED), 1)), 'r.-'); grid on; xlabel('Subcarrier q');
    ylabel('Magnitude of complex mean CFR'); title('Frequency-domain ECA check');
    legend('Static estimate', 'Residual mean', 'Location', 'best');
end
savePng(outDir, 'Fig18_residual_energy_and_CFR_check');

%% Save range/clutter results for the next step: Doppler Section 3.4
% Save both IFFT and centered delay order, with the original packet timestamps.
h_range_empty = R(1).h;
h_range_walk = R(2).h;
h_dynamic_empty = E(1).hDynamic;
h_dynamic_walk = E(2).hDynamic;
h_dynamic_empty_centered = E(1).hDynamicCentered;
h_dynamic_walk_centered = E(2).hDynamicCentered;
Hdynamic_empty = E(1).Hdynamic;
Hdynamic_walk = E(2).Hdynamic;
h_static_empty = E(1).hStatic;
h_static_walk = E(2).hStatic;
save(fullfile(outDir, 'ESP32_range_clutter.mat'), ...
    'h_range_empty', 'h_range_walk', 'h_dynamic_empty', 'h_dynamic_walk', ...
    'h_dynamic_empty_centered', 'h_dynamic_walk_centered', 'Hdynamic_empty', 'Hdynamic_walk', ...
    'h_static_empty', 'h_static_walk', 't_empty', 't_walk', 'q', 'USED', 'n', 'tau_ns', 'range_m', ...
    'R', 'E', 'Q', 'B', 'Ts', 'df', 'fc', 'c0', 'Nlos', 'maskPSF', 'maskPSFRect', 'wFast');
fprintf('\nSaved range/clutter outputs to %s\n', fullfile(outDir, 'ESP32_range_clutter.mat'));
%% 5. Doppler processing 
% NUDFT using packet timestamps 
% Apply slow-time Hamming after ECA; use the sum of weights for normalization.
% Display band is approximate for irregular sampling.

fMaxRequested = 40; % Hz, upper display limit
Nstft = 32; % 32 observations per sliding window
hopPackets = 1; %  slide by one valid packet
NdelaySTFT = []; % []: strongest walking residual bin within +/-2 bins; override e.g. -2:2
fprintf('\n================ PART 5: DOPPLER PROCESSING ================\n');
DP = struct([]);
rates = zeros(1, 2);
spans = zeros(1, 2);
for k = 1:2
    t = R(k).t(:);
    assert(numel(t) >= 2 && all(isfinite(t)) && all(diff(t) >= 0), ...
        'Doppler requires at least two finite, chronological timestamps: %s', labels{k});
    assert(t(end)>t(1), 'Zero timestamp span: %s', labels{k});
    spans(k) = t(end)-t(1);
    rates(k) = (numel(t)-1)/spans(k);
end
fMax = min(fMaxRequested, min(rates)/2);
% Estimate the integration interval from the packet span and median gap.
for k = 1:2
    t = R(k).t(:);
    t = t-t(1);
    P = numel(t);
    gaps = diff(t);
    Tint = t(end)+median(gaps(gaps>0));
    p = -floor(fMax*Tint):floor(fMax*Tint);
    fD = p/Tint;
    W = exp(-1i*2*pi*(fD(:)*t.'));
    % Rectangular-window comparison.
    Grect = W*fftshift(R(k).hRect, 2);
    % Hamming at packet timestamps.
    wSlow = hammingAtTimes(t);
    Gbefore = W*(R(k).hCentered .* wSlow);
    Gafter = W*(E(k).hDynamicCentered .* wSlow);
    DP(k).wSlow = wSlow;
    DP(k).GammaRectBefore = Grect;
    DP(k).powerRectBefore = abs(Grect/P).^2;
    DP(k).dcErrorUnweighted = max(abs(mean(E(k).hDynamicCentered, 1)));
    DP(k).t = t;
    DP(k).Tint = Tint;
    DP(k).p = p;
    DP(k).fD = fD;
    DP(k).vEquivalent = velocityScale*fD;
    DP(k).GammaBefore = Gbefore;
    DP(k).GammaAfter = Gafter;
    
    % Normalize the Doppler maps.
    DP(k).powerBefore = abs(Gbefore/sum(wSlow)).^2;
    DP(k).powerAfter = abs(Gafter/sum(wSlow)).^2;
    DP(k).samplingWindowRect = abs(sum(W, 2)/P).^2;
    DP(k).samplingWindow = abs(W*wSlow/sum(wSlow)).^2;
    DP(k).dcError = max(abs(Gafter(p == 0, :)))/sum(wSlow);
    DP(k).rate = rates(k);
    fprintf('\n--- %s ---\n', labels{k});
    fprintf('P = %d, Tint = %.3f s, Doppler spacing 1/Tint = %.3f Hz\n', P, Tint, 1/Tint);
    fprintf('Mean interval rate %.2f packets/s, maximum gap %.1f ms\n', rates(k), 1000*max(gaps));
    fprintf('Unweighted residual DC (ECA check): %.3e; Hamming-weighted DC: %.3e\n', DP(k).dcErrorUnweighted, DP(k).dcError);
    fprintf('Weighted DC need not be zero after ordinary (unweighted) ECA.\n');
    clear W Gbefore Gafter Grect
end
fprintf('Common displayed Doppler band: +/- %.2f Hz (practical limit, not guaranteed alias-free).\n', fMax);

%% Figure 19: range-Doppler maps before and after ECA
% Shared colour scale.
peakRDM = max([max(DP(1).powerBefore(:)), max(DP(2).powerBefore(:)), ...
               max(DP(1).powerAfter(:)), max(DP(2).powerAfter(:)), 1e-12]);
rdmCL = 10*log10(peakRDM)+[-65 0];

figure('Name', '19 - Range-Doppler maps before and after ECA', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    subplot(2, 2, k); plotDopplerMap(DP(k).fD, range_m(rangeView), DP(k).powerBefore(:, rangeView).', rdmCL);
    title([labels{k} ': before ECA']);
    subplot(2, 2, k+2); plotDopplerMap(DP(k).fD, range_m(rangeView), DP(k).powerAfter(:, rangeView).', rdmCL);
    title([labels{k} ': after ECA']);
end
savePng(outDir, 'Fig19_range_Doppler_before_after');

%% Figure 20: Doppler spectrum over selected range bins, before/after ECA
if isempty(NdelaySTFT)
    candidates = find(abs(n) <= 2);
    [~, ib] = max(E(2).powerAfter(candidates));
    NdelaySTFT = n(candidates(ib)); % same bin used in both datasets; not a verified target range
end
stftMask = ismember(n, NdelaySTFT);
assert(any(stftMask), 'Select at least one valid delay bin.');
figure('Name', '20 - Doppler power spectra', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    subplot(1, 2, k); plot(DP(k).fD, 10*log10(max(sum(DP(k).powerBefore(:, stftMask), 2), 1e-15)), 'k-'); hold on;
    plot(DP(k).fD, 10*log10(max(sum(DP(k).powerAfter(:, stftMask), 2), 1e-15)), 'r-'); grid on;
    xlabel('Doppler frequency (Hz)'); ylabel('Summed delay-bin power (dB re 1)');
    title([labels{k} ': selected delay bins']); legend('Before ECA', 'After ECA', 'Location', 'best');
    xlim([-fMax fMax]);
end
savePng(outDir, 'Fig20_Doppler_spectra');

%% Figure 21: sampling spectral window, irregular timing diagnostic
figure('Name', '21 - Doppler sampling spectral window', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    subplot(1, 2, k); plot(DP(k).fD, 10*log10(max(DP(k).samplingWindowRect, 1e-12)), 'k--'); hold on;
    plot(DP(k).fD, 10*log10(max(DP(k).samplingWindow, 1e-12)), 'b-'); grid on;
    legend('Rectangular', 'Hamming', 'Location', 'best'); xlabel('Doppler frequency (Hz)');
    ylabel('Normalized sampling-window power (dB)'); title([labels{k} ': leakage from irregular sampling']);
    xlim([-fMax fMax]); ylim([-100 1]);
end
savePng(outDir, 'Fig21_sampling_spectral_window');

%% Sliding non-uniform STFT -- 32 observations,
% Common STFT frequency grid; actual window durations are kept separately.


Twindow = Nstft/min(rates); % nominal shared frequency grid, not fixed time windows
fSTFT = (-max(1, floor(fMax*Twindow)):max(1, floor(fMax*Twindow)))/Twindow;
fSTFT = fSTFT(abs(fSTFT) <= fMax+eps(fMax));
if numel(fSTFT)<3
    fSTFT = [-fMax 0 fMax];
end
for k = 1:2
    t = DP(k).t;
    y = E(k).hDynamicCentered(:, stftMask);
    starts = 1:hopPackets:numel(t)-Nstft+1;
    centers = (t(starts)+t(starts+Nstft-1))/2;
    centers = centers(:).';
    Pwin = Nstft*ones(1, numel(starts));
    winDuration = NaN(size(Pwin));
    maxGap = NaN(size(Pwin));
    powerSTFT = NaN(numel(fSTFT), numel(starts));
    powerByBin = NaN(numel(fSTFT), nnz(stftMask), numel(starts));
    for j = 1:numel(starts)
        in = starts(j)+(0:Nstft-1);
        tw = t(in)-t(in(1));
        gaps = diff(tw);
        positive = gaps(gaps>0);
        if isempty(positive)
            continue;
        end
        winDuration(j) = tw(end)+median(positive);
        maxGap(j) = max(gaps);
        w = hammingAtTimes(tw);
        G = NUDFT(tw, y(in, :).*w, fSTFT);
        powerByBin(:, :, j) = abs(G/sum(w)).^2;
        powerSTFT(:, j) = sum(powerByBin(:, :, j), 2);
    end
    DP(k).TwindowNominal = Twindow;
    DP(k).Nstft = Nstft;
    DP(k).hopPackets = hopPackets;
    DP(k).windowDuration = winDuration;
    DP(k).windowMaxGap = maxGap;
    DP(k).fSTFT = fSTFT;
    DP(k).vSTFTEquivalent = velocityScale*fSTFT;
    DP(k).tSTFT = centers;
    DP(k).Pwin = Pwin;
    DP(k).STFTpower = powerSTFT;
    DP(k).STFTpowerByBin = powerByBin;
    DP(k).STFTbins = n(stftMask);
    fprintf('%s STFT: %d packets/window, %d packet hop, median actual Tint %.3f s, %d windows\n', ...
        labels{k}, Nstft, hopPackets, median(winDuration, 'omitnan'), numel(Pwin));
end

%% Figure 22: time-Doppler spectrogram after ECA
% Shared spectrogram colour scale.

a = [DP(1).STFTpower(:);DP(2).STFTpower(:)];
a = a(isfinite(a));
peakSTFT = max([a;1e-12]);
stftCL = 10*log10(peakSTFT)+[-50 0];
figure('Name', '22 - Dynamic micro-Doppler spectrogram', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    subplot(2, 1, k);
    z = 10*log10(max(DP(k).STFTpower, 1e-15));
    z(~isfinite(DP(k).STFTpower)) = NaN;
    plotIrregularSpectrogram(DP(k).tSTFT, fSTFT, z); axis xy; caxis(stftCL); colorbar; xlabel('Time (s)');
    ylabel('Doppler frequency (Hz)');
    title(sprintf('%s: %d-packet Hamming STFT, bin(s) %s', labels{k}, Nstft, mat2str(NdelaySTFT)));
end
savePng(outDir, 'Fig22_micro_Doppler_spectrogram');

%% Figure 23: STFT support and actual duration

figure('Name', '23 - STFT packet support and actual integration time', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    subplot(2, 2, k); plot(DP(k).tSTFT, DP(k).Pwin, 'b.-'); grid on; ylim([0 Nstft+5]);
    xlabel('Window center time (s)'); ylabel('Valid packets'); title(labels{k});
    subplot(2, 2, k+2); plot(DP(k).tSTFT, DP(k).windowDuration, 'b.-'); hold on;
    plot(DP(k).tSTFT, DP(k).windowMaxGap, 'r.-'); grid on; xlabel('Window center time (s)'); ylabel('Seconds');
    legend('Actual integration duration', 'Largest packet gap', 'Location', 'best');
end
savePng(outDir, 'Fig23_STFT_packet_support');

%% 6. Equivalent velocity plots
% Use the presentation's equivalent velocity scale: lambda*fD/2.
% The bistatic path-length rate has magnitude lambda*abs(fD).

fprintf('\nEquivalent velocity scale = %.6f (m/s)/Hz; display band +/- %.3f m/s.\n', ...
    velocityScale, velocityScale*fMax);

%% Figure 24: range-Doppler maps before and after ECA
% Shared colour scale.

peakRDM = max([max(DP(1).powerBefore(:)), max(DP(2).powerBefore(:)), ...
               max(DP(1).powerAfter(:)), max(DP(2).powerAfter(:)), 1e-12]);
rdmCL = 10*log10(peakRDM)+[-65 0];
figure('Name', '24 - Range-velocity maps before and after ECA (m/s)', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    subplot(2, 2, k);
    plotVelocityMap(DP(k).vEquivalent, range_m(rangeView), DP(k).powerBefore(:, rangeView).', rdmCL);
    title([labels{k} ': before ECA']);
    subplot(2, 2, k+2);
    plotVelocityMap(DP(k).vEquivalent, range_m(rangeView), DP(k).powerAfter(:, rangeView).', rdmCL);
    title([labels{k} ': after ECA']);
end
savePng(outDir, 'Fig24_range_velocity_before_after');

%% Figure 25: Doppler spectrum over selected range bins, before/after ECA

stftMask = ismember(n, NdelaySTFT);
assert(any(stftMask), 'Select at least one valid delay bin.');
figure('Name', '25 - Equivalent velocity power spectra (m/s)', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    subplot(1, 2, k); plot(DP(k).vEquivalent, 10*log10(max(sum(DP(k).powerBefore(:, stftMask), 2), 1e-15)), 'k-');
    hold on;
    plot(DP(k).vEquivalent, 10*log10(max(sum(DP(k).powerAfter(:, stftMask), 2), 1e-15)), 'r-'); grid on;
    xlabel('Equivalent radial velocity (m/s)'); ylabel('Summed delay-bin power (dB re 1)');
    title([labels{k} ': selected delay bins']); legend('Before ECA', 'After ECA', 'Location', 'best');
    xlim(velocityScale*[-fMax fMax]);
end
savePng(outDir, 'Fig25_velocity_spectra');

%% Figure 26: sampling spectral window, irregular timing diagnostic

figure('Name', '26 - Sampling spectral window (equivalent velocity axis)', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    subplot(1, 2, k); plot(DP(k).vEquivalent, 10*log10(max(DP(k).samplingWindowRect, 1e-12)), 'k--'); hold on;
    plot(DP(k).vEquivalent, 10*log10(max(DP(k).samplingWindow, 1e-12)), 'b-'); grid on;
    legend('Rectangular', 'Hamming', 'Location', 'best'); xlabel('Equivalent velocity offset (m/s)');
    ylabel('Normalized sampling-window power (dB)'); title([labels{k} ': leakage from irregular sampling']);
    xlim(velocityScale*[-fMax fMax]); ylim([-100 1]);
end
savePng(outDir, 'Fig26_sampling_window_velocity_axis');

%% Figure 27: time-Doppler spectrogram after ECA
% Shared spectrogram colour scale.

a = [DP(1).STFTpower(:);DP(2).STFTpower(:)];
a = a(isfinite(a));
peakSTFT = max([a;1e-12]);
stftCL = 10*log10(peakSTFT)+[-50 0];
figure('Name', '27 - Dynamic velocity spectrogram (m/s)', 'Color', 'w', 'Units', 'pixels');
for k = 1:2
    subplot(2, 1, k);
    z = 10*log10(max(DP(k).STFTpower, 1e-15));
    z(~isfinite(DP(k).STFTpower)) = NaN;
    plotIrregularSpectrogram(DP(k).tSTFT, DP(k).vSTFTEquivalent, z); axis xy; caxis(stftCL); colorbar;
    xlabel('Time (s)'); ylabel('Equivalent radial velocity (m/s)');
    title(sprintf('%s: %d-packet Hamming STFT, bin(s) %s', labels{k}, Nstft, mat2str(NdelaySTFT)));
end
savePng(outDir, 'Fig27_velocity_spectrogram');

%% processing-chain comparison
% Compare the three processing chains on a common grid and colour scale.
peakComparison = max([peakRDM, max(DP(1).powerRectBefore(:)), max(DP(2).powerRectBefore(:))]);
comparisonCL = 10*log10(peakComparison)+[-65 0];
unitNames = {'Hz', 'm/s'};
for unit = 1:2
    figure('Name', sprintf(' Fig. 3 chain comparison (%s)', unitNames{unit}), ...
        'Color', 'w', 'Units', 'pixels');
    for k = 1:2
        powers = {DP(k).powerRectBefore, DP(k).powerBefore, DP(k).powerAfter};
        stage = {'No window / no ECA', 'Hamming / no ECA', 'Hamming / ECA'};
        for j = 1:3
            subplot(2, 3, (k-1)*3+j);
            if unit == 1
                plotDopplerMap(DP(k).fD, range_m(rangeView), powers{j}(:, rangeView).', comparisonCL);
            else
                plotVelocityMap(DP(k).vEquivalent, range_m(rangeView), powers{j}(:, rangeView).', comparisonCL);
            end
            title([labels{k} ': ' stage{j}]);
        end
    end
    if unit == 1
        savePng(outDir, 'Fig28__chain_comparison_Hz');
    else
        savePng(outDir, 'Fig29__chain_comparison_mps');
    end
end

%% Doppler check
% Synthetic check of Doppler sign and frequency.

ttest = (0:199)'/100 + 0.001*sin((0:199)'*1.7);
fTest = -20:0.5:20;
fTrue = 7.5;
ytest = exp(1i*2*pi*fTrue*ttest);
gtest = NUDFT(ttest, ytest.*hammingAtTimes(ttest), fTest);
[~, ip] = max(abs(gtest));
assert(abs(fTest(ip)-fTrue)<1e-10, 'Synthetic Doppler sign/frequency check failed.');
fprintf('Synthetic Hamming-weighted irregular-time tone: true %.2f Hz, recovered %.2f Hz.\n', fTrue, fTest(ip));
save(fullfile(outDir, 'ESP32_full_processing.mat'), 'DP', 'R', 'E', 'S', 'D', 'C', 'q', 'n', 'range_m', ...
    'USED', 'LO', 'HI', 'Q', 'B', 'Ts', 'df', 'fc', 'c0', 'Nlos', 'Twindow', 'Nstft', 'hopPackets', 'NdelaySTFT', 'fMax', 'labels', 'lambda', 'velocityScale', 'wFast', 'maskPSF', 'maskPSFRect');
fprintf('\nSaved complete synchronization, range, ECA and Doppler results in:\n%s\n', outDir);

%% 32-packet range-Doppler maps at selected times
load(fullfile(pwd, 'FullBand_Hamming__Figures', 'ESP32_full_processing.mat'));

tBursts = [9.5, 19, 30]; % Burst center times (seconds)
t = DP(2).t(:); % Walking person timestamps
Hdyn = E(2).hDynamicCentered; % Dynamic CIR after ECA (P x Q)
rangeView = abs(n) <= 8; % Range display: -60 m to +60 m
fGrid = linspace(-fMax, fMax, 256); % Smooth Doppler grid (Hz)

figure('Name', '32-Packet Range-Doppler Maps at Bursts', 'Color', 'w', 'Units', 'pixels');
for b = 1:numel(tBursts)
    % Select 32 packets around the burst.
    [~, midIdx] = min(abs(t - tBursts(b)));
    i1 = max(1, midIdx - floor(Nstft/2));
    i2 = min(numel(t), i1 + Nstft - 1);
    i1 = i2 - Nstft + 1;
    in = i1:i2;

    % Slow-time window.
    tw = t(in) - t(in(1));
    w = 0.54 - 0.46*cos(2*pi*tw / tw(end));

    % Range-Doppler transform.
    W = exp(-1i*2*pi*(fGrid(:) * tw.'));
    G = W * (Hdyn(in, rangeView) .* w);
    P_dB = 10*log10(max(abs(G / sum(w)).^2, 1e-15));

    subplot(1, 3, b); imagesc(fGrid, range_m(rangeView), P_dB.'); axis xy; colorbar;
    clim([max(P_dB(:))-45, max(P_dB(:))]); % 45 dB dynamic range
    xlabel('Doppler frequency (Hz)'); ylabel('Excess path c\tau (m)');
    title(sprintf('t \\approx %.1f s (32 packets)', tBursts(b)));
end

[~, linIdx] = max(P_dB(:));
[fIdx, rIdx] = ind2sub(size(P_dB), linIdx);
fPeak = fGrid(fIdx);
fprintf('t ≈ %.1f s: Peak fD = %+.2f Hz | v_path = %.3f m/s | v_eq = %.3f m/s\n', ...
    tBursts(b), fPeak, lambda*abs(fPeak), (lambda/2)*abs(fPeak));

%% Local functions
function S = syncFullBand(H, q, USED, Nlos, df)
    Q = numel(q);
    N = size(H, 1);
    Hf = fftshift(H, 2);
    Hf(:, ~USED) = 0; % Null and guard bins are not CSI observations
    qUsed = q(USED);
    A = [ones(nnz(USED), 1), qUsed(:)];
    r = (Nlos-1)/2;

    S.Hsync = complex(NaN(N, Q));
    S.phaseBefore = NaN(N, Q);
    S.phaseAfter = NaN(N, Q);
    S.offset = NaN(N, 1);
    S.slope = NaN(N, 1);
    S.delay = NaN(N, 1);
    S.gain = NaN(N, 1);
    S.resid = NaN(N, 1);
    S.dom = NaN(N, 1);
    S.valid = false(N, 1);

    for i = 1:N
        X = Hf(i, :); % one complete 40 MHz packet
        if any(~isfinite(X(USED))) || ~any(abs(X(USED))>0)
            continue;
        end

        cir = ifft(ifftshift(X));

        % Find and isolate the strongest path.
        [~, dom] = max(abs(cir).^2);
        near = mod(dom-1+(-r:r), Q)+1;
        losCir = complex(zeros(1, Q));
        losCir(near) = cir(near);

        losF = fftshift(fft(losCir));

        % Unwrap the phase across the active subcarriers.
        p = unwrap(angle(losF(USED)));

        % Fit one phase line (Eq. 4).
        beta = A \ p(:);
        phi = beta(1);
        slope = beta(2);
        tau = -slope/(2*pi*df);
        model = phi + slope*q;
        correction = exp(-1i*model);

        % Estimate the reference gain.
        losComp = losF .* correction;
        gain = mean(abs(losComp(USED)));
        if ~isfinite(gain) || gain <= 1e-9
            continue;
        end

        % Correct the original CSI using the fitted parameters.
        Hsync = X .* correction / gain;
        Hsync(~USED) = 0;

        S.Hsync(i, :) = Hsync;
        S.phaseBefore(i, USED) = p;
        S.phaseAfter(i, USED) = p-model(USED);
        S.offset(i) = angle(exp(1i*phi));
        S.slope(i) = slope;
        S.delay(i) = tau;
        S.gain(i) = gain;
        S.resid(i) = sqrt(mean((p-model(USED)).^2));
        S.dom(i) = dom;
        S.valid(i) = true;
    end
end

%% CSV loader
function d = loadEsp32Csv(file)
    fid = fopen(file, 'r');
    assert(fid ~= -1, 'Cannot open CSV: %s', file);
    cleanup = onCleanup(@() fclose(fid));
    header = strtrim(strsplit(fgetl(fid), ','));
    fmt = ['%f%s%f%s' repmat('%f', 1, numel(header)-4)];
    C = textscan(fid, fmt, 'Delimiter', ',');
    col = @(name) C{find(strcmp(header, name), 1)};
    keep = col('sig_mode') == 1 & col('stbc') == 0 & ...
           col('cwb') == 1 & col('csi_length_bytes') == 384;
    assert(any(keep), 'No matching HT40 packets in %s', file);
    re = zeros(numel(keep), 128);
    im = re;
    for b = 0:127
        re(:, b+1) = col(sprintf('re_%03d', b+64));
        im(:, b+1) = col(sprintf('im_%03d', b+64));
    end
    H = re+1i*im;
    t = col('time_s');
    keep = keep & isfinite(t) & all(isfinite(H), 2);
    assert(any(keep), 'No finite HT40 packets in %s', file);
    d.file = file;
    d.H = H(keep, :);
    d.t = t(keep)-t(find(keep, 1));
    d.seq = col('packet_seq');
    d.seq = d.seq(keep);
    d.rssi = col('rssi_dbm');
    d.rssi = d.rssi(keep);
    d.noise = col('noise_floor_dbm');
    d.noise = d.noise(keep);
    d.N = nnz(keep);
end

%% Phase fit comparison
function C = compareFits(S, q, LO, HI, USED)
    N = size(S.phaseBefore, 1);
    Alo = [ones(nnz(LO), 1), q(LO).'];
    Ahi = [ones(nnz(HI), 1), q(HI).'];
    fields = {'rmsLowerOnlyHi', 'rmsFullHi', 'rmsSeparateHi', 'rmsLowerOnly', 'rmsFull', 'rmsSeparate', 'offsetDiff'};
    for f = 1:numel(fields)
        C.(fields{f}) = NaN(N, 1);
    end
    wrap = @(x) angle(exp(1i*x));
    rmsVal = @(x) sqrt(mean(x.^2));
    for i = find(S.valid).'
        p = S.phaseBefore(i, :);
        bl = Alo\p(LO).';
        bh = Ahi\p(HI).';
        mL = bl(1)+bl(2)*q;
        eL = wrap(p-mL);
        eF = wrap(S.phaseAfter(i, :));
        eSep = NaN(size(q));
        eSep(LO) = eL(LO);
        eSep(HI) = wrap(p(HI)-(bh(1)+bh(2)*q(HI)));
        C.rmsLowerOnlyHi(i) = rmsVal(eL(HI));
        C.rmsFullHi(i) = rmsVal(eF(HI));
        C.rmsSeparateHi(i) = rmsVal(eSep(HI));
        C.rmsLowerOnly(i) = rmsVal(eL(USED));
        C.rmsFull(i) = rmsVal(eF(USED));
        C.rmsSeparate(i) = rmsVal(eSep(USED));
        C.offsetDiff(i) = wrap(bh(1)-bl(1));
    end
end

function savePng(outDir, name)
    print(gcf, fullfile(outDir, [name '.png']), '-dpng', '-r150');
end

% Plot range using the recorded timestamps.
function plotRangeMap(t, r, h, cl)
    z = 20*log10(max(abs(h.'), 1e-12));
    if numel(t)>1 && all(diff(t)>0)
        surface(t.', r(:), z, 'EdgeColor', 'none', 'FaceColor', 'flat'); view(2); axis tight; xlabel('Time (s)');
    else
        imagesc(1:numel(t), r, z); xlabel('Packet index');
    end
    axis xy; caxis(cl); colorbar; ylabel('Signed excess-path delay x c (m)');
end

% Fourier transform at irregular packet times.
function [G, W] = NUDFT(t, y, f)
    t = t(:);
    f = f(:);
    assert(size(y, 1) == numel(t), 'NUDFT packet dimension mismatch.');
    W = exp(-1i*2*pi*(f*t.'));
    G = W*y;
end

function plotDopplerMap(f, r, p, cl)
    imagesc(f, r, 10*log10(max(p, 1e-15))); axis xy; caxis(cl); colorbar; xlabel('Doppler frequency (Hz)');
    ylabel('Signed excess-path delay x c (m)');
end

% Equivalent velocity map.
function plotVelocityMap(v, r, p, cl)
    imagesc(v, r, 10*log10(max(p, 1e-15))); axis xy; caxis(cl); colorbar;
    xlabel('Equivalent radial velocity (m/s)'); ylabel('Signed excess-path delay x c (m)');
end

% Hamming window using elapsed time.
function w = hammingAtTimes(t)
    t = t(:);
    span = t(end)-t(1);
    if span <= 0
        w = ones(size(t));
        return;
    end
    w = 0.54-0.46*cos(2*pi*(t-t(1))/span);
end

% Plot irregular STFT times; average duplicate centers for display.
function plotIrregularSpectrogram(t, f, z)
    t = t(:).';
    f = f(:);
    [tu, ~, group] = unique(t, 'stable');
    if numel(tu)<numel(t)
        zz = NaN(size(z, 1), numel(tu));
        for k = 1:numel(tu)
            zz(:, k) = 10*log10(mean(10.^(z(:, group == k)/10), 2, 'omitnan'));
        end
        t = tu;
        z = zz;
    end
    if numel(t) == 1
        te = t+[-0.5 0.5];
    else
        te = [t(1)-(t(2)-t(1))/2, (t(1:end-1)+t(2:end))/2, t(end)+(t(end)-t(end-1))/2];
    end
    fe = [f(1)-(f(2)-f(1))/2; (f(1:end-1)+f(2:end))/2; f(end)+(f(end)-f(end-1))/2];
    Zpad = [z z(:, end); z(end, :) z(end, end)];
    surface(te, fe, zeros(size(Zpad)), Zpad, 'EdgeColor', 'none', 'FaceColor', 'flat'); view(2); axis tight;
end
