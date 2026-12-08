function GMP_micro_doppler(movingFile, rxPol, removeTranslation, windowSamples, selectedFrequencyHz)
% Plot the Doppler FFT and STFT of one coherent receive channel.
% Use the original output filename so its transmit polarization can be read.
% A false third argument includes the target-center Doppler.
% For a sweep file, select one carrier with the optional fifth argument (Hz).
% Reads frequency_GHz output and legacy frequency_hz files.
arguments
    movingFile (1,1) string
    rxPol (1,1) string {mustBeMember(rxPol, ["V", "H"])} = "V"
    removeTranslation (1,1) logical = true
    windowSamples (1,1) double {mustBeInteger, mustBeGreaterThanOrEqual(windowSamples, 4)} = 64
    selectedFrequencyHz double = []
end

[~, fileName, extension] = fileparts(movingFile);
if ~strcmpi(extension, '.txt')
    error('Select a completed geometry-moving TXT output.');
end
polTokens = regexp(char(fileName), ...
    '_Mono_([HV])_[0-9]+pts(?:_alpha[^_]+)?_GeometryMLFMAMoving_', 'tokens');
if isempty(polTokens)
    error('The Geometry Moving filename must identify transmit polarization with _Mono_H_ or _Mono_V_.');
end
txPol = string(polTokens{end}{1});

T = readtable(movingFile, 'FileType', 'text', 'Delimiter', char(9));
if ismember('frequency_GHz', T.Properties.VariableNames)
    frequencyValues = T.frequency_GHz;
    frequencyUnitHz = 1e9;
elseif ismember('frequency_hz', T.Properties.VariableNames)
    frequencyValues = T.frequency_hz;
    frequencyUnitHz = 1;
else
    error('The output must contain a frequency_GHz or frequency_hz column.');
end
availableFrequencies = unique(frequencyValues);
if isempty(availableFrequencies) || any(~isfinite(availableFrequencies)) || ...
        any(availableFrequencies <= 0)
    error('The output must contain positive finite carrier frequencies.');
end
frequencyList = strjoin(compose('%.17g', availableFrequencies * frequencyUnitHz), ', ');
if isempty(selectedFrequencyHz)
    if numel(availableFrequencies) ~= 1
        error('Select a carrier with the fifth argument (Hz). Available frequencies (Hz): %s.', frequencyList);
    end
    selectedFrequency = availableFrequencies(1);
elseif ~isscalar(selectedFrequencyHz) || ~isfinite(selectedFrequencyHz) || selectedFrequencyHz <= 0
    error('The selected carrier frequency must be a positive finite scalar in Hz.');
else
    selectedFrequency = selectedFrequencyHz / frequencyUnitHz;
end
% Match in the file's units, avoiding an extra GHz -> Hz rounding step.
if ~any(availableFrequencies == selectedFrequency)
    error('The selected carrier is not in the output. Available frequencies (Hz): %s.', frequencyList);
end
selectedRows = frequencyValues == selectedFrequency;
carrierFrequencyHz = frequencyValues(selectedRows) * frequencyUnitHz;
T = T(selectedRows, :);
t = T.time_s;
sampleCount = height(T);
if sampleCount < windowSamples || ~isequal(T.idx, (0:sampleCount-1).') || ...
        any(~isfinite(t))
    error('The output must contain at least one complete window and consecutive time indices.');
end
timeSteps = diff(t);
dt = median(timeSteps);
if dt <= 0 || max(abs(timeSteps - dt)) > 1e-6*dt
    error('Doppler analysis requires uniform slow-time samples.');
end
Fs = 1/dt;
f0 = carrierFrequencyHz(1);
if ~isfinite(f0) || f0 <= 0 || any(carrierFrequencyHz ~= f0)
    error('Select an output with one carrier frequency.');
end

if rxPol == "V"
    s = complex(T.Ev_re, T.Ev_im);
else
    s = complex(T.Eh_re, T.Eh_im);
end
if any(~isfinite(s)) || any(~isfinite(T.range_delta_m))
    error('The selected channel contains nonfinite echo or range samples.');
end

label = "TX " + txPol + " / RX " + rxPol;
if removeTranslation
    k = 2*pi*f0/299792458;
    s = s .* exp(1j*2*k*T.range_delta_m);
    label = label + " | Center motion compensated";
end

fftPower = abs(fftshift(fft(s .* hann(sampleCount, 'periodic')))).^2;
fftFrequency = (-floor(sampleCount/2):ceil(sampleCount/2)-1).' * (Fs/sampleCount);
window = hann(windowSamples, 'periodic');
overlap = floor(0.75*windowSamples);
nfft = max(256, 2^nextpow2(windowSamples));
[S, f, tau] = spectrogram(s, window, overlap, nfft, Fs, 'centered');
stftPower = abs(S).^2;

figure('Name', 'Geometry Moving Doppler');
subplot(2, 1, 1);
plot(fftFrequency, peakRelativeDb(fftPower));
xlabel('Doppler frequency (Hz)');
ylabel('Relative power (dB)');
title(label);
grid on;

subplot(2, 1, 2);
imagesc(t(1) + tau, f, peakRelativeDb(stftPower));
axis xy;
xlabel('Slow time (s)');
ylabel('Doppler frequency (Hz)');
colorbar;
end

function db = peakRelativeDb(power)
db = 10*log10(max(power/max(max(power(:)), realmin), 1e-8));
end
