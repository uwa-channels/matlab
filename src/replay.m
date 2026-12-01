function output = replay(input, fs, array_index, channel, varargin)
% REPLAY Passes a passband signal through an underwater acoustic channel.
%
% OUTPUT = REPLAY(INPUT, FS, ARRAY_INDEX, CHANNEL) returns the received OUTPUT
% signal after the INPUT passband signal is processed through the CHANNEL.
% FS is the sampling frequency of the INPUT signal, ARRAY_INDEX specifies the
% hydrophone indices, and CHANNEL is a struct containing the estimated
% channel coefficients and other relevant parameters.
%
% OUTPUT = REPLAY(INPUT, FS, ARRAY_INDEX, CHANNEL, START) specifies the START
% index of the channel traces for reproducibility.
%
% Inputs:
%    input               - Input passband signal (time-by-array).
%    fs                  - Sampling frequency of the input signal in Hz.
%    array_index         - Indices of the hydrophones.
%    channel             - Struct containing parameters and impulse responses.
%    varargin            - Optional parameter specifying the start time index.
%
% Outputs:
%    output              - Processed output signal.
%
% Example:
%    See example_replay.m.
%
% Other m-files required: None
% Subfunctions: validate_inputs
% Toolbox required: Signal Processing Toolbox (for resample function).
% MAT-files required: Channel MAT-file.
%
% See also: noisegen.m
%
% Author: Zhengnan Li
% Email : uwa-channels@ofdm.link
%
% License: MIT
%
% Revision history:
%   - Apr.  1, 2025: Initial release.
%   - May.  1, 2025: Replaced resample with interp1 (spline) for channel
%                    impulse response interpolation along the time axis.
%   - Mar.  1, 2026: Fixed start index off-by-one; distinguished phi_hat
%                    (delay + phase) from theta_hat (phase only).
%   - May. 30, 2026: Added power scaling to sqrt(M)/sqrt(sum(pwr)).
%   - Jul.  7, 2026: Removed normalization from replay.m.
%   - Jul.  8, 2026: Vectorized the time-varying convolution (sum over the
%                    L filter taps instead of a per-sample dot product).
%   - Sep. 16, 2026: Fixed a one-sample offset between the impulse response
%                    and the phase trajectory that multiplies it.  h_hat was
%                    interpolated onto (start + 0:N-1)/fs_delay while the
%                    phase came from phi_hat(start : start+N-1), whose samples
%                    sit at (start-1 : start+N-2)/fs_delay, so every output
%                    sample carried a phase one sample of fs_delay too early.
%                    unpack.m already used the correct origin.
%   - Oct. 27, 2026: The delay drift is reinserted relative to the starting
%                    sample.  phi_hat accumulates over the whole record, and
%                    its absolute value, up to hundreds of samples, shifted a
%                    late replay so far that the end of the signal was cut
%                    off.  The fixed 20-sample buffer is replaced by one
%                    sized to the largest delay in the window, so the output
%                    length matches the Python package.
%   - Nov.  3, 2026: f_resamp may be a vector with one factor per
%                    hydrophone in the file, indexed by array_index like the
%                    rows of phi_hat; a scalar still applies to all of them.
%                    Each column is resampled by its own factor and the
%                    shorter ones are zero-padded to the longest.
%   - Dec.  1, 2026: The delay drift is reinserted relative to one reference
%                    for the whole array, the largest phi_hat among all the
%                    hydrophones in the file at the starting sample.  The
%                    reference used to be each hydrophone's own value, which
%                    shifted each by a different delay and lost the phase
%                    between hydrophones.
%

%% Simple checks
validate_inputs(input, fs, array_index, channel);

%% Unpacking variables
fs_delay = channel.params.fs_delay; % Sampling rate in delay domain.
fs_time = channel.params.fs_time; % Sampling rate in time.
fc = channel.params.fc; % Channel center frequency.
M = length(array_index); % Number of array elements in user's input.
L = size(channel.h_hat, 1); % Length of channel estimator.

%% Convert to baseband and resample the baseband to fs_delay
[p, q] = rat(fs_delay/fs);
baseband = input .* exp(-2j*pi*fc*(0:size(input, 1) - 1).'/fs);
baseband = resample(baseband, p, q);
T = length(baseband);

%% Assign random start point in time (for reproducibility only)
T_max = size(channel.h_hat, 3) / fs_time * fs_delay;
if nargin ~= 5
    start = randi([1, T_max - T - L]);
else
    start = varargin{end};
end

%% Room for the delay drift
% phi_hat accumulates over the whole record, so the drift is taken relative
% to the starting sample.  The reference is one value for the whole array,
% that of the hydrophone that leads at the starting sample, taken over every
% hydrophone in the file: a constant in phi_hat is a time shift, so one
% reference per hydrophone would shift each by a different delay and change
% the phase between them.  The leading hydrophone starts aligned with the
% input, wherever in the channel the replay starts, and the others follow by
% their own delays.  A negative drift delays the signal, so the output gets
% enough extra samples to hold the largest delay in the window.
buffer = 0;
if isfield(channel, 'phi_hat')
    phi_ref = max(channel.phi_hat(:, start));
    phi_window = channel.phi_hat(array_index, start:start+T+L-1) - phi_ref;
    buffer = max(0, ceil(-min(phi_window, [], 'all') / (2 * pi * fc) * fs_delay));
end

%% Convolution and insert the drift
output = zeros(T+buffer+L, M);
baseband = [zeros(L-1, 1); baseband; zeros(L-1, 1)];
channel_time = (0:size(channel.h_hat, 3) - 1) ./ fs_time;
% phi_hat(:, n) is the trajectory at time (n-1)/fs_delay, the same origin
% channel_time uses for h_hat and the same one unpack.m assumes, so the
% samples starting at index `start` sit at (start-1)/fs_delay onwards.
signal_time = ((0:T + L + buffer - 1) + start - 1) ./ fs_delay;
N = T + L - 1;
for m = 1:M
    h_hat_m = flip(squeeze(channel.h_hat(:, array_index(m), :)).', 2);
    ir = interp1(channel_time, h_hat_m, signal_time, 'spline', 0);

    % Time-varying convolution
    conv_out = zeros(N, 1);
    for l = 1:L
        conv_out = conv_out + ir(1:N, l) .* baseband(l:l+N-1);
    end

    if isfield(channel, 'phi_hat')
        phi_m = channel.phi_hat(array_index(m), :) - phi_ref;
        phase = exp(1j * phi_m(start:start+N-1)).';
        output(1:N, m) = conv_out .* phase;
        % Insert the drift. Past the end of phi_hat, hold its last value.
        idx = min((0:T + L + buffer - 1) + start, numel(phi_m));
        drift = phi_m(idx) ./ (2 * pi * fc);
        output(:, m) = interp1(signal_time, output(:, m), signal_time+drift, 'spline', 0);
    elseif isfield(channel, 'theta_hat')
        phase = exp(1j * channel.theta_hat(array_index(m), start:start+N-1)).';
        output(1:N, m) = conv_out .* phase;
    else
        output(1:N, m) = conv_out;
    end
end

%% Resample to match the original sampling rate and upshift to fc
output = resample(output, q, p, 'Dimension', 1);
output = 2 .* real(output .*exp(2j*pi*fc*(0:size(output, 1) - 1).'/fs));

%% Bulk resampling, one factor per hydrophone
% f_resamp holds one factor for every hydrophone in the file, or a single
% factor for all of them.  The factors differ, so the columns come out with
% different lengths; the shorter ones are zero-padded to the longest.
if isfield(channel, 'f_resamp')
    f_resamp = channel.f_resamp(:);
    if ~isscalar(f_resamp)
        f_resamp = f_resamp(array_index);
    end
    f_resamp = repmat(f_resamp, M / numel(f_resamp), 1);
    columns = cell(1, M);
    for m = 1:M
        [p2, q2] = rat(f_resamp(m));
        columns{m} = resample(output(:, m), p2, q2);
    end
    output = zeros(max(cellfun(@numel, columns)), M);
    for m = 1:M
        output(1:numel(columns{m}), m) = columns{m};
    end
end

end


function validate_inputs(input, fs, index, channel)
% Channel version checking
assert(channel.version >= 1.0, ...
    'The minimum version of the channel matrix is 1.0, and you have %.1f.', ...
    channel.version);

% Get constants
T = size(input, 1);
T = T / fs;
N = size(channel.h_hat, 2);
T_max = size(channel.h_hat, 3);
T_max = T_max / channel.params.fs_time;

% Check the signal lengths
assert(T < T_max, ...
    'Duration of the input signal, %.2fms, should be no larger than %.2fms.', ...
    T*1e3, T_max*1e3);

% Check the hydrophone indices
assert(length(unique(index)) == length(index), ...
    'array_index must not contain duplicate indices.');
assert(min(index) >= 1 && max(index) <= N, ...
    'array_index must be positive integers and cannot exceed %d.', N);

% Check the resampling factors
if isfield(channel, 'f_resamp')
    f = channel.f_resamp;
    assert(isnumeric(f) && isreal(f) && all(isfinite(f(:))) && all(f(:) > 0), ...
        'replay:invalidFResamp', 'f_resamp must be positive and finite.');
    assert(isscalar(f) || numel(f) == N, 'replay:invalidFResamp', ...
        'f_resamp must be a scalar or have one factor per hydrophone (%d), not %d.', ...
        N, numel(f));
end
end

% [EOF]
