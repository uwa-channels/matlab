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
%   - Dec.  2, 2026: phi_hat is reinserted as it is, and the output is a
%                    window on the result that starts a whole number of
%                    samples from `start`, where the hydrophone that leads
%                    arrives.  A replay from `start` now equals a replay
%                    from sample 1 of the input preceded by zeros.  The
%                    drift used to be taken relative to each hydrophone's
%                    own value at `start`, which shifted each by a different
%                    delay and lost the delay and phase between hydrophones.
%                    The room at the end of the output covers the delay at
%                    the time the last sample arrives.
%   - Dec.  6, 2026: The whole convolution must fit in the record: a
%                    `start` that does not allow it is an error, and a
%                    random one is drawn from those that do.  The last
%                    snapshot of h_hat is held through its interval.
%

%% Simple checks
validate_inputs(array_index, channel);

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

%% Choose a start whose entire convolution fits inside the record
N = T + L - 1;
record_samples = ceil(size(channel.h_hat, 3) * fs_delay / fs_time);
last_start = record_samples - N + 1;
assert(last_start >= 1, 'replay:inputTooLong', ...
    'The convolution exceeds the channel duration.');
if isempty(varargin)
    start = randi(last_start);
else
    start = varargin{1};
    assert(numel(varargin) == 1 && isnumeric(start) && isscalar(start) && ...
        isreal(start) && start == fix(start) && start >= 1 && start <= last_start, ...
        'replay:invalidStart', 'Start must be an integer from 1 to %d.', last_start);
end

%% Room for the delay drift
% phi_hat is reinserted as it is, so a replay from sample `start` gives what
% a replay from sample 1 gives when the input is preceded by zeros.  phi_hat
% accumulates over the whole record, and late in it the drift advances or
% delays the signal by up to hundreds of samples, so the output is a window
% on that result.  It starts `lead` samples before `start` (after it, when
% lead is negative), where the hydrophone that leads arrives, among all the
% hydrophones in the file, and it has enough extra samples to hold the
% largest delay.  lead is a whole number, the same for every hydrophone.
lead = 0;
buffer = 0;
if isfield(channel, 'phi_hat')
    to_samples = fs_delay / (2 * pi * fc);
    N_phi = size(channel.phi_hat, 2);
    % The drift that counts is the one at the time the signal arrives, lead
    % samples before start, so lead is raised until it covers that drift.
    arrival = @(n) max(channel.phi_hat(:, min(max(start - n, 1), N_phi))) * to_samples;
    lead = ceil(arrival(0));
    while arrival(lead) > lead
        lead = lead + 1;
    end
    % The same holds at the end: the delay that counts is the one at the time
    % the last sample arrives, inside the room, so the room is raised until
    % it covers the largest delay within it.  The output already has one
    % sample more than the convolution, so only whole samples of delay need
    % room.
    room = @(b) floor(lead - min(channel.phi_hat(array_index, ...
        min(max((0:T+L+b-1) + start - lead, 1), N_phi)), [], 'all') * to_samples);
    buffer = max(0, room(0));
    while room(buffer) > buffer
        buffer = room(buffer);
    end
end

%% Convolution and insert the drift
output = zeros(T+buffer+L, M);
baseband = [zeros(L-1, 1); baseband; zeros(L-1, 1)];
channel_time = (0:size(channel.h_hat, 3) - 1) ./ fs_time;
% phi_hat(:, n) is the trajectory at time (n-1)/fs_delay, the same origin
% channel_time uses for h_hat and the same one unpack.m assumes, so the
% samples starting at index `start` sit at (start-1)/fs_delay onwards.
signal_time = ((0:T + L + buffer - 1) + start - 1) ./ fs_delay;
tap_time = min(signal_time(1:N), channel_time(end));
for m = 1:M
    h_hat_m = flip(reshape(channel.h_hat(:, array_index(m), :), L, []).', 2);
    if numel(channel_time) == 1
        ir = repmat(h_hat_m, N, 1);
    else
        ir = reshape(interp1(channel_time, h_hat_m, tap_time, 'spline'), N, L);
    end

    % Time-varying convolution
    conv_out = zeros(N, 1);
    for l = 1:L
        conv_out = conv_out + ir(1:N, l) .* baseband(l:l+N-1);
    end

    if isfield(channel, 'phi_hat')
        % The output starts ceil(lead*q/p) samples of fs before the input,
        % and the carrier it is shifted up with starts there too, so that
        % much phase comes off.
        phi_m = channel.phi_hat(array_index(m), :);
        phase = exp(1j * (phi_m(start:start+N-1) - 2 * pi * fc * ceil(lead * q / p) / fs)).';
        output(1:N, m) = conv_out .* phase;
        % Insert the drift.  Output sample n is lead samples before
        % signal_time(n), so the drift is read that much earlier.  Outside
        % phi_hat, hold its first or last value.
        idx = min(max((0:T + L + buffer - 1) + start - lead, 1), numel(phi_m));
        drift = phi_m(idx) ./ (2 * pi * fc) - lead / fs_delay;
        output(:, m) = interp1(signal_time, output(:, m), signal_time+drift, 'spline', 0);
    elseif isfield(channel, 'theta_hat')
        phase = exp(1j * channel.theta_hat(array_index(m), start:start+N-1)).';
        output(1:N, m) = conv_out .* phase;
    else
        output(1:N, m) = conv_out;
    end
end

%% Resample to match the original sampling rate and upshift to fc
% The window starts lead samples of fs_delay before the input, which is not
% always a whole number of samples of fs.  Zeros in front bring it to one,
% and the surplus is cut afterwards, so the output stays on the sampling
% grid of the input.
z = mod(-lead, p);
output = resample([zeros(z, M); output], q, p, 'Dimension', 1);
output = output(floor(z * q / p)+1:end, :);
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


function validate_inputs(index, channel)
% Channel version checking
assert(channel.version >= 1.0, ...
    'The minimum version of the channel matrix is 1.0, and you have %.1f.', ...
    channel.version);

N = size(channel.h_hat, 2);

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
