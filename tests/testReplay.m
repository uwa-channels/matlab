classdef testReplay < matlab.unittest.TestCase
    % TESTREPLAY Unit tests for replay.m
    %
    % Tests {static, mobile} x {theta_hat, phi_hat} across various speed
    % configurations, and f_resamp (bulk Doppler, Watermark) with one factor
    % per hydrophone.
    %
    %   theta_hat: phase tracking only. h_hat drifts with motion.
    %   phi_hat:   phase + delay tracking. h_hat is static.
    %   f_resamp:  testVectorFResamp, testVectorFResampSharedCIR,
    %              testFResampLengthChecked, testFResampIsExact,
    %              testPhiHatRampEqualsFResamp and
    %              testSignedSpeedAndAcceleration.
    %
    % Other m-files required: replay.m
    % Subfunctions: place_taps, compensate_doppler, randsamples
    % Toolbox required: Signal Processing Toolbox (for resample, findpeaks).
    % MAT-files required: None.
    %
    % See also: replay.m, est.m
    %
    % Author: Zhengnan Li, Claude
    % Email : uwa-channels@ofdm.link
    %
    % License: MIT
    %
    % Revision history:
    %   - Feb. 27, 2026: Initial release.
    %   - Jul. 10, 2026: Added testReplayPower: channel-isolation and
    %                    output-power checks for the array_index API.
    %   - Nov.  3, 2026: Added testVectorFResamp and testFResampLengthChecked
    %                    for one resampling factor per hydrophone, and
    %                    testVectorFResampSharedCIR, which draws them.
    %                    Removed the scalar f_resamp (Watermark) cases.
    %   - Nov.  9, 2026: testReplayPower normalizes h_hat as the channel
    %                    files are, to M/N_s with N_s = fs_delay/R samples
    %                    per symbol, confines its response to the signal
    %                    band, and checks that a unit-power probe over the
    %                    full channel length gives output powers summing to
    %                    M, for N_s = 1 and N_s = 2.
    %   - Dec.  2, 2026: Added testDelayAndPhaseBetweenHydrophones,
    %                    testStartEqualsLeadingZeros,
    %                    testStartEqualsLeadingZerosOnArray and
    %                    testMatchesTheFormatEquations, the last two at a
    %                    steady, an accelerating and a varying speed;
    %                    testOutputLength counts the delay from the start of
    %                    the output.
    %   - Dec.  6, 2026: Added testPhaseFollowsTheFormatEquations,
    %                    testFinalIntervalAndStartBounds and
    %                    testRecedingTerminalBurst.
    %   - Dec.  9, 2026: The equations of phi_hat put each sample at the
    %                    instant it arrives, t - phi_hat(t)/(2*pi*fc), which
    %                    the two tests of the format equations and
    %                    testRecedingTerminalBurst now expect.  Added
    %                    testPhiHatRampEqualsFResamp.
    %   - Dec. 10, 2026: f_resamp is a ramp of phi_hat in replay, so the
    %                    columns of testVectorFResamp and
    %                    testVectorFResampSharedCIR have one length, and a
    %                    column is compared with the replay alone from where
    %                    that one starts.  testPhiHatRampEqualsFResamp takes
    %                    its reference from resample, with theta_hat and
    %                    phi_hat too.  Added testFResampIsExact.
    %   - Dec. 18, 2026: Added testSignedSpeedAndAcceleration, with the four
    %                    signs of speed and acceleration, with and without
    %                    f_resamp, 4 s into the record.  It covers
    %                    f_resamp = 0.9999915, below 1, too.

    properties (Constant)
        c = 1500;
        fs_tx = 48e3;
        start = 1000;
    end

    properties (TestParameter)
        nsd = struct('fullBand', 1, 'halfBand', 2);
        % How the speed of a receiver changes; see drift_of.
        motion = {'steady', 'accelerating', 'varying'};
        tracking = {'phi_hat', 'theta_hat'};
        params = { ...
            ...
            ... %% === Static ===
            ...
            struct( ... % Case 1
            'label', 'static_theta', ...
            'fc', 12e3, 'fs_delay', 10e3, 'fs_time', 20, ...
            'M', 3, 'n_path', 8, 'R', 4e3, 'Tmp', 15e-3, ...
            'coeff', 1.5, 'd', 0.5, 'channel_time', 5, ...
            'tracking', 'theta', ...
            'v_const', 0, 'v_amp', 0, 'n_cycles', 0), ...
            struct( ... % Case 2
            'label', 'static_phi', ...
            'fc', 12e3, 'fs_delay', 10e3, 'fs_time', 20, ...
            'M', 3, 'n_path', 8, 'R', 4e3, 'Tmp', 15e-3, ...
            'coeff', 1.5, 'd', 0.5, 'channel_time', 5, ...
            'tracking', 'phi', ...
            'v_const', 0, 'v_amp', 0, 'n_cycles', 0), ...
            ...
            ... %% === Low speed AUV (1 m/s) + mild sway ===
            ...
            struct( ... % Case 3
            'label', 'low_speed_theta', ...
            'fc', 12e3, 'fs_delay', 10e3, 'fs_time', 20, ...
            'M', 3, 'n_path', 8, 'R', 4e3, 'Tmp', 15e-3, ...
            'coeff', 1.5, 'd', 0.5, 'channel_time', 5, ...
            'tracking', 'theta', ...
            'v_const', 1, 'v_amp', 0.2, 'n_cycles', 2), ...
            struct( ... % Case 4
            'label', 'low_speed_phi', ...
            'fc', 12e3, 'fs_delay', 10e3, 'fs_time', 20, ...
            'M', 3, 'n_path', 8, 'R', 4e3, 'Tmp', 15e-3, ...
            'coeff', 1.5, 'd', 0.5, 'channel_time', 5, ...
            'tracking', 'phi', ...
            'v_const', 1, 'v_amp', 0.2, 'n_cycles', 2), ...
            ...
            ... %% === Moderate speed (3 m/s) + platform sway ===
            ...
            struct( ... % Case 5
            'label', 'moderate_speed_theta', ...
            'fc', 12e3, 'fs_delay', 10e3, 'fs_time', 100, ...
            'M', 2, 'n_path', 8, 'R', 4e3, 'Tmp', 15e-3, ...
            'coeff', 1.5, 'd', 0.5, 'channel_time', 5, ...
            'tracking', 'theta', ...
            'v_const', 3, 'v_amp', 0.5, 'n_cycles', 3), ...
            struct( ... % Case 6
            'label', 'moderate_speed_phi', ...
            'fc', 12e3, 'fs_delay', 10e3, 'fs_time', 100, ...
            'M', 2, 'n_path', 8, 'R', 4e3, 'Tmp', 15e-3, ...
            'coeff', 1.5, 'd', 0.5, 'channel_time', 5, ...
            'tracking', 'phi', ...
            'v_const', 3, 'v_amp', 0.5, 'n_cycles', 3), ...
            ...
            ... %% === High speed (5 m/s) + strong sway ===
            ...
            struct( ... % Case 7
            'label', 'high_speed_theta', ...
            'fc', 12e3, 'fs_delay', 10e3, 'fs_time', 100, ...
            'M', 2, 'n_path', 6, 'R', 4e3, 'Tmp', 15e-3, ...
            'coeff', 1.5, 'd', 0.5, 'channel_time', 5, ...
            'tracking', 'theta', ...
            'v_const', 5, 'v_amp', 1.0, 'n_cycles', 4), ...
            struct( ... % Case 8
            'label', 'high_speed_phi', ...
            'fc', 12e3, 'fs_delay', 10e3, 'fs_time', 100, ...
            'M', 2, 'n_path', 6, 'R', 4e3, 'Tmp', 15e-3, ...
            'coeff', 1.5, 'd', 0.5, 'channel_time', 5, ...
            'tracking', 'phi', ...
            'v_const', 5, 'v_amp', 1.0, 'n_cycles', 4), ...
            ...
            ... %% === Negative drift (closing) + sway ===
            ...
            struct( ... % Case 9
            'label', 'closing_theta', ...
            'fc', 12e3, 'fs_delay', 10e3, 'fs_time', 100, ...
            'M', 2, 'n_path', 8, 'R', 4e3, 'Tmp', 15e-3, ...
            'coeff', 1.5, 'd', 0.5, 'channel_time', 5, ...
            'tracking', 'theta', ...
            'v_const', -3, 'v_amp', 0.5, 'n_cycles', 3), ...
            struct( ... % Case 10
            'label', 'closing_phi', ...
            'fc', 12e3, 'fs_delay', 10e3, 'fs_time', 100, ...
            'M', 2, 'n_path', 8, 'R', 4e3, 'Tmp', 15e-3, ...
            'coeff', 1.5, 'd', 0.5, 'channel_time', 5, ...
            'tracking', 'phi', ...
            'v_const', -3, 'v_amp', 0.5, 'n_cycles', 3), ...
            ...
            ... %% === Pure sway, no drift ===
            ...
            struct( ... % Case 11
            'label', 'sway_only_theta', ...
            'fc', 12e3, 'fs_delay', 10e3, 'fs_time', 100, ...
            'M', 3, 'n_path', 8, 'R', 4e3, 'Tmp', 15e-3, ...
            'coeff', 1.5, 'd', 0.5, 'channel_time', 5, ...
            'tracking', 'theta', ...
            'v_const', 0, 'v_amp', 1.5, 'n_cycles', 5), ...
            struct( ... % Case 12
            'label', 'sway_only_phi', ...
            'fc', 12e3, 'fs_delay', 10e3, 'fs_time', 100, ...
            'M', 3, 'n_path', 8, 'R', 4e3, 'Tmp', 15e-3, ...
            'coeff', 1.5, 'd', 0.5, 'channel_time', 5, ...
            'tracking', 'phi', ...
            'v_const', 0, 'v_amp', 1.5, 'n_cycles', 5), ...
            ...
            ... %% === Single element, high speed ===
            ...
            struct( ... % Case 13
            'label', 'single_elem_theta', ...
            'fc', 12e3, 'fs_delay', 8e3, 'fs_time', 100, ...
            'M', 1, 'n_path', 8, 'R', 4e3, 'Tmp', 15e-3, ...
            'coeff', 1.5, 'd', 0.5, 'channel_time', 5, ...
            'tracking', 'theta', ...
            'v_const', 4, 'v_amp', 1.2, 'n_cycles', 3), ...
            struct( ... % Case 14
            'label', 'single_elem_phi', ...
            'fc', 12e3, 'fs_delay', 8e3, 'fs_time', 100, ...
            'M', 1, 'n_path', 8, 'R', 4e3, 'Tmp', 15e-3, ...
            'coeff', 1.5, 'd', 0.5, 'channel_time', 5, ...
            'tracking', 'phi', ...
            'v_const', 4, 'v_amp', 1.2, 'n_cycles', 3), ...
            };
    end

    methods (TestMethodSetup)
        function setRandomSeed(~)
            rng(1994);
        end
    end

    methods (Test)

        function testReplayFunction(testCase, params)

            c = testCase.c;
            fs = testCase.fs_tx;
            start = testCase.start;
            p = params;

            %% 1. Multipath geometry
            path_delay_0 = [0; sort(randsamples( ...
                (pi/3:p.Tmp*1e3) / 1e3, p.n_path - 1)).'];

            incremental_delay = (0:p.M-1) * p.d / c;
            path_delay_0 = path_delay_0 + incremental_delay;
            path_delay_0 = path_delay_0 - min(path_delay_0, [], 'all');

            path_gain = exp(-path_delay_0 * p.coeff ./ p.Tmp);
            c_p = path_gain .* exp(-1j * 2 * pi * p.fc * path_delay_0);

            %% 2. Motion model
            T_ch = p.channel_time;
            N_time = round(T_ch * p.fs_time);
            N_delay = round(T_ch * p.fs_delay);

            t_snapshots = (0:N_time-1) / p.fs_time;
            t_delay = (1:N_delay) / p.fs_delay;

            if p.n_cycles > 0
                omega_osc = 2*pi*p.n_cycles / T_ch;
            end

            dtau_snap = (p.v_const / c) * t_snapshots;
            if p.n_cycles > 0
                dtau_snap = dtau_snap ...
                    - p.v_amp / (c * omega_osc) ...
                    * (cos(omega_osc * t_snapshots) - 1);
            end

            phi = -2*pi*p.fc * (p.v_const/c) .* t_delay;
            if p.n_cycles > 0
                phi = phi + p.fc * p.v_amp * T_ch / (c * p.n_cycles) ...
                    * (cos(omega_osc * t_delay) - 1);
            end

            %% 3. Build h_hat
            L = ceil(p.fs_delay * p.Tmp * 1.5);
            has_motion = (p.v_const ~= 0) || (p.v_amp ~= 0);

            if strcmp(p.tracking, 'theta') && has_motion
                h_hat = zeros(L, p.M, N_time);
                for k = 1:N_time
                    h_hat(:, :, k) = place_taps(L, p.M, ...
                        path_delay_0 + dtau_snap(k), ...
                        c_p, p.Tmp, p.fs_delay);
                end
            else
                h_hat_static = place_taps(L, p.M, ...
                    path_delay_0, c_p, p.Tmp, p.fs_delay);
                h_hat = repmat(h_hat_static, 1, 1, N_time);
            end

            %% 4. Assemble channel struct
            channel = struct();
            channel.h_hat = h_hat;
            channel.params.fs_delay = p.fs_delay;
            channel.params.fs_time = p.fs_time;
            channel.params.fc = p.fc;
            channel.version = 1.0;

            switch p.tracking
                case 'theta'
                    channel.theta_hat = repmat(phi, p.M, 1);
                case 'phi'
                    channel.phi_hat = repmat(phi, p.M, 1);
            end

            %% 5. Transmit signal
            data_symbols = randi([0, 1], 4095, 1) * 2 - 1;
            baseband = resample(data_symbols, fs / p.R, 1);
            passband = real(baseband .* exp(1j*2*pi*p.fc ...
                * (0:length(baseband)-1).'/fs));
            input = [zeros(round(fs/10), 1); passband; zeros(round(fs/10), 1)];

            %% 6. Replay
            r = replay(input, fs, 1:p.M, channel, start);

            %% 7. Phase field for compensation
            switch p.tracking
                case 'theta'
                    phi_field = channel.theta_hat;
                case 'phi'
                    phi_field = channel.phi_hat;
                otherwise
                    phi_field = zeros(p.M, length(t_delay));
            end

            %% 8. Cross-correlation and verification
            baseband_ref = baseband;

            % Replay time window
            [p_rs, q_rs] = rat(p.fs_delay / fs);
            T_baseband = length(resample(baseband, p_rs, q_rs));
            t_replay_start = (start - 1) / p.fs_delay;
            t_replay_end = (start + T_baseband + L) / p.fs_delay;

            figure('Name', p.label);

            % --- h_hat waterfall ---
            subplot(221);
            delay_axis = (0:L-1) / p.fs_delay * 1e3;
            imagesc(delay_axis, t_snapshots, ...
                squeeze(abs(channel.h_hat(:, 1, :))).');
            ylabel('Time [s]'); xlabel('Delay [ms]');
            title('|h_{hat}| (element 1)');
            colorbar;
            hold on;
            yline(t_replay_start, 'r--', 'LineWidth', 1.5);
            yline(t_replay_end, 'r--', 'LineWidth', 1.5);

            % --- Speed from phase ---
            subplot(222);
            dphi = diff(phi_field(1, :));
            dt = 1 / p.fs_delay;
            v_inst = -dphi / (dt * 2 * pi * p.fc) * c;
            t_speed = (0:length(v_inst)-1) / p.fs_delay;
            plot(t_speed, v_inst);
            % A constant speed differs from sample to sample only by rounding
            % error (~1e-12 m/s); a span of at least 1 m/s keeps the axis from
            % zooming in on it.
            v_mid = (max(v_inst) + min(v_inst)) / 2;
            v_half = max(0.55 * (max(v_inst) - min(v_inst)), 0.5);
            ylim(v_mid + [-v_half, v_half]);
            xlabel('Time [s]'); ylabel('Speed [m/s]');
            switch p.tracking
                case 'theta'
                    title('Instantaneous speed (from \theta)');
                case 'phi'
                    title('Instantaneous speed (from \phi)');
                otherwise
                    title('Instantaneous speed (no tracking field)');
            end
            grid on;
            hold on;
            xline(t_replay_start, 'r--', 'LineWidth', 1.5);
            xline(t_replay_end, 'r--', 'LineWidth', 1.5);

            % --- Ground truth + Cross-correlation (merged) ---
            subplot(2, 1, 2); hold on;
            colors = lines(p.M);
            max_xcor = 0;
            sync_idx = zeros(1, p.M);
            criteria = false(1, p.M);

            % Plot ground truth stems first
            for m = 1:p.M
                stem(path_delay_0(:, m)*1e3, path_gain(:, m), ...
                    'Color', colors(m, :), 'MarkerSize', 6);
            end

            for m = 1:p.M
                v_m = r(:, m) .* exp(-2j*pi*p.fc * (0:size(r,1)-1).'/fs);

                if has_motion
                    v_m = compensate_doppler(v_m, fs, p.fc, ...
                        p.fs_delay, phi_field(m, :), start);
                end

                [xcor, lags] = xcorr(v_m, baseband_ref);

                xcor(lags <= 0) = [];
                lags(lags <= 0) = [];

                [~, sync_idx(m)] = max(abs(xcor));

                if m == 1
                    sync_ref = sync_idx(1);
                    max_xcor = max(abs(xcor));
                end
                lags_shifted = lags - sync_ref;
                xcor_norm = abs(xcor) / max_xcor;

                win = (lags_shifted >= -0.2*p.Tmp*fs) ...
                    & (lags_shifted <=  1.5*p.Tmp*fs);
                xcor_win = xcor_norm(win);
                lags_win = lags_shifted(win);

                min_gain = min(abs(path_gain(:, m))) * 0.6;
                min_sep = min(diff(sort(path_delay_0(:, m)))) * fs * 0.7;
                [~, locs] = findpeaks(xcor_win, ...
                    'NPeaks', p.n_path, ...
                    'MinPeakHeight', min_gain, ...
                    'MinPeakDistance', min_sep);

                xaxis = lags_win / fs * 1e3;
                plot(xaxis, xcor_win, '--', 'Color', colors(m, :));
                plot(xaxis(locs), xcor_win(locs), 'x', ...
                    'Color', colors(m, :), 'MarkerSize', 10);

                % Weighted mean delay comparison
                n_found = length(locs);
                if n_found == p.n_path
                    est_delays = sort(lags_win(locs) / fs);
                    true_delays = sort(path_delay_0(:, m));
                    [~, idx_t] = sort(path_delay_0(:, m));
                    true_gains = path_gain(idx_t, m);
                    tol = 2e-4 * p.n_path;
                    criteria(m) = sum(abs(est_delays(:) - true_delays) .* true_gains) < tol;
                end
            end

            xlabel('Delay [ms]'); ylabel('Path gain / |Xcorr|');
            xlim([-0.2*p.Tmp*1e3, 1.5*p.Tmp*1e3]);
            title('Ground truth + Cross-correlation');

            if all(criteria)
                result = 'PASSED';
            else
                result = 'FAILED';
            end
            sgtitle(sprintf('%s: %s', p.label, result), 'Interpreter', 'none');

            testCase.verifyTrue(all(criteria), ...
                sprintf('Peak delay mismatch for case: %s', p.label));
        end

        function testReplayPower(testCase, nsd)
            % Two checks for the array_index API and the h_hat normalization:
            %   1. Isolation: replaying through a single hydrophone must equal the
            %      corresponding column of a replay through all hydrophones (same
            %      start). This holds only because output normalization was removed,
            %      so each channel is processed independently of the selected set.
            %   2. Power: a channel file estimated at N_s = fs_delay/R samples
            %      per symbol holds a response confined to the signal band
            %      |f| <= R/2, and its h_hat is normalized so that the energy
            %      over the taps and all M hydrophones, averaged over time, is
            %      M/N_s.  A unit-power passband signal of bandwidth R replayed
            %      through all M hydrophones over the full length of the
            %      channel must then give output powers that sum to M.  A subset
            %      of the hydrophones need not give a proportional share of M,
            %      since their powers differ, and a short signal need not give
            %      M, since it sees only part of the fading.

            c = testCase.c;
            fs = testCase.fs_tx;

            fc = 12e3; R = 4e3; fs_delay = nsd * R; fs_time = 20;
            M = 4; n_path = 8; Tmp = 15e-3; coeff = 1.5; d = 0.5;
            T_ch = 5;

            %% 1. Multipath geometry, with a Doppler shift on each path
            % The shifts move the fades of the frequency response across the
            % band during the channel, as fading does, so that a replay over
            % the full length averages them.  A static channel keeps its
            % fades, and its output power depends on where they fall.
            path_delay_0 = [0; sort(randsamples( ...
                (pi/3:Tmp*1e3) / 1e3, n_path - 1)).'];
            incremental_delay = (0:M-1) * d / c;
            path_delay_0 = path_delay_0 + incremental_delay;
            path_delay_0 = path_delay_0 - min(path_delay_0, [], 'all');
            path_gain = exp(-path_delay_0 * coeff ./ Tmp);
            c_p = path_gain .* exp(-1j * 2 * pi * fc * path_delay_0);
            f_doppler = 4 * (rand(n_path, 1) - 0.5);   % within +/- 2 Hz

            L = ceil(fs_delay * Tmp * 1.5);
            N_time = round(T_ch * fs_time);
            h_hat = zeros(L, M, N_time);
            for k = 1:N_time
                rotation = exp(2j * pi * f_doppler * (k - 1) / fs_time);
                h_hat(:, :, k) = place_taps(L, M, path_delay_0, ...
                    c_p .* rotation, Tmp, fs_delay);
            end

            %% 2. Confine the response to the signal band, as an estimate is
            % The cutoff R/2 is 1/N_s of the Nyquist frequency fs_delay/2.
            if nsd > 1
                n_fir = 64;
                h_hat = filter(fir1(n_fir, 1/nsd), 1, ...
                    cat(1, h_hat, zeros(n_fir, M, N_time)), [], 1);
            end
            L = size(h_hat, 1);

            %% 3. Normalize as the channel files are: energy M/N_s
            E_avg = sum(abs(h_hat).^2, 'all') / N_time;
            h_hat = sqrt(M / nsd / E_avg) * h_hat;

            channel = struct();
            channel.h_hat = h_hat;
            channel.params.fs_delay = fs_delay;
            channel.params.fs_time = fs_time;
            channel.params.fc = fc;
            channel.version = 1.0;

            %% 4. Unit-power passband probe in the signal band, as long as the channel
            % The probe is 0.9 R wide: with N_s = 1 the band fills the whole
            % delay band, and the resampler in replay attenuates its edges,
            % which would cost a probe of width R about 6% of its power.
            % replay needs T + L samples at fs_delay after the start, and
            % the channel holds N_time / fs_time * fs_delay of them.
            B = 0.9 * R;
            T_max = N_time / fs_time * fs_delay;
            n_sym = floor((T_max - L - 2) / fs_delay * B);
            data_symbols = sign(randn(n_sym, 1)) + 1j * sign(randn(n_sym, 1));
            [p, q] = rat(fs / B);
            baseband = resample(data_symbols, p, q);
            passband = real(baseband .* exp(1j*2*pi*fc*(0:length(baseband)-1).'/fs));
            passband = passband ./ sqrt(mean(passband.^2));

            %% 5. Replay one channel, and all channels, from the first sample
            target_ch = 3;
            r_single = replay(passband, fs, target_ch, channel, 1);
            r_all = replay(passband, fs, 1:M, channel, 1);

            %% 6. Check 1: isolation
            n = min(size(r_single, 1), size(r_all, 1));
            ref = r_all(1:n, target_ch);
            err = max(abs(r_single(1:n, 1) - ref)) / max(abs(ref));
            testCase.verifyLessThan(err, 1e-10, ...
                sprintf(['Single-channel replay does not match column %d of the ' ...
                'full replay (relative err = %.2e).'], target_ch, err));

            %% 7. Check 2: the output powers over all M hydrophones sum to M
            % The output energy is divided by the input length, so the tail
            % that the channel adds to the output does not lower the power.
            P = sum(r_all.^2, 1) / length(passband);
            testCase.verifyEqual(sum(P), M, 'RelTol', 0.05, ...
                sprintf(['Output powers sum to %.3f, not M = %d, with N_s = %d ' ...
                'and h_hat normalized to M/N_s.'], sum(P), M, nsd));
        end

        function testLateStartKeepsTheEnd(testCase)
            % A replay late in a drifting channel must not lose either end
            % of the input, whichever way the delay drifts.
            %
            % phi_hat accumulates over the whole record, so late in a channel
            % whose delay drifts steadily its absolute value is large.  replay
            % reinserts the drift relative to the starting sample;
            % reinserting the absolute drift shifted the output by all of it,
            % which cut off the end of the signal when the delay grows
            % (receding) and its beginning when it shrinks (closing).  The
            % delay here drifts by 2 ms per second, so 15 s in it is 30 ms,
            % against 1 ms of change across the 0.5 s input.  A burst at each
            % end of the input must survive.

            fs = 96e3; fc = 13e3; fs_delay = 8e3;
            x = zeros(0.5 * fs, 1);
            b = 0.005 * fs;
            burst = cos(2 * pi * fc * (0:b-1).' / fs);
            x(1:b) = burst;
            x(end-b+1:end) = burst;

            for rate = [2e-3, -2e-3]   % receding, closing
                channel = drift_channel(fc, fs_delay, 400, 64, rate);
                early = replay(x, fs, 1, channel, 1001);
                late = replay(x, fs, 1, channel, 15 * fs_delay + 1);

                ratio = sum(late.^2) / sum(early.^2);
                testCase.verifyGreaterThan(ratio, 0.9, sprintf(['Delay rate ', ...
                    '%+g: a replay 15 s in carries %.2f of the energy of one ', ...
                    'at the start; part of the signal was cut off.'], rate, ratio));
                testCase.verifyLessThan(ratio, 1.1);
                w = 0.05 * fs;
                head = sum(late(1:w).^2) / sum(late.^2);
                tail = sum(late(end-w+1:end).^2) / sum(late.^2);
                testCase.verifyGreaterThan(head, 0.3, sprintf(['Delay rate ', ...
                    '%+g: the burst at the start of the input is missing ', ...
                    '(%.2f).'], rate, head));
                testCase.verifyGreaterThan(tail, 0.3, sprintf(['Delay rate ', ...
                    '%+g: the burst at the end of the input is missing ', ...
                    '(%.2f).'], rate, tail));
            end
        end

        function testFinalIntervalAndStartBounds(testCase)
            c = drift_channel(1100, 1000, 20, 2, 0);
            x = cos(2*pi*1100*(0:79)'/4000);
            for tracked = [true false]
                if ~tracked
                    c = rmfield(c, 'phi_hat');
                end
                ref = replay(x, 4000, 1, c, 1);
                testCase.verifyGreaterThan(norm(ref), 1);
                testCase.verifyEqual(replay(x, 4000, 1, c, 980), ref, 'AbsTol', 1e-10);
                testCase.verifyError(@() replay(x, 4000, 1, c, 981), 'replay:invalidStart');
                full = repmat(x, 50, 1);
                full = full(1:3996);
                testCase.verifyEqual(replay(full, 4000, 1, c), replay(full, 4000, 1, c, 1));
            end
        end

        function testRecedingTerminalBurst(testCase)
            rate = 0.25;
            c = drift_channel(1100, 1000, 40, 2, rate);
            t = (0:3599)'/4000;
            x = exp(-0.5*((t-0.89)/0.002).^2).*cos(2*pi*1100*t);
            y = replay(x, 4000, 1, c, 1);
            ref = replay([x; zeros(400,1)], 4000, 1, c, 1);
            [~, peak] = max(abs(hilbert(y)));
            testCase.verifyEqual((peak-1)/4000, 0.89*(1+rate), 'AbsTol', 0.003);
            testCase.verifyEqual(sum(y.^2)/sum(ref.^2), 1, 'AbsTol', 0.01);
        end

        function testOutputLength(testCase)
            % The output is T + L samples at fs_delay, T the input length at
            % fs_delay and L the number of taps, plus, with phi_hat or f_resamp, the
            % whole samples of delay the drift reaches in the output window,
            % counted from the start of that window.  The Python package
            % returns the same length.
            %
            % The window starts a whole number of samples from the start of
            % the replay, at or just before the arrival.  With a delay
            % growing at a constant rate r, the arrival is r*(start-1) = 2.5
            % samples late here, so the window starts 2 samples late, and
            % the delay at its end is r*(start+T+L) samples, 2 of which the
            % window has already taken.  A shrinking delay needs no room,
            % and neither do theta_hat and no tracking.  f_resamp = 1 + r is
            % the same growing delay.

            fs = 96e3; fc = 13e3; fs_delay = 8e3; L = 64; n0 = 1251;
            x = randn(0.5 * fs, 1);
            T = ceil(numel(x) * fs_delay / fs);
            up = fs / fs_delay;
            rate = 2e-3;

            channel = drift_channel(fc, fs_delay, 400, L, rate);
            testCase.verifyEqual(numel(replay(x, fs, 1, channel, n0)), ...
                (T + L + floor(rate * (n0 + T + L) - 2)) * up, ...
                'phi_hat, growing delay: output length');

            channel = drift_channel(fc, fs_delay, 400, L, -rate);
            testCase.verifyEqual(numel(replay(x, fs, 1, channel, n0)), ...
                (T + L) * up, 'phi_hat, shrinking delay: output length');

            channel.theta_hat = channel.phi_hat;
            channel = rmfield(channel, 'phi_hat');
            testCase.verifyEqual(numel(replay(x, fs, 1, channel, n0)), ...
                (T + L) * up, 'theta_hat: output length');

            channel = rmfield(channel, 'theta_hat');
            testCase.verifyEqual(numel(replay(x, fs, 1, channel, n0)), ...
                (T + L) * up, 'no tracking: output length');

            channel.f_resamp = 1 + rate;
            testCase.verifyEqual(numel(replay(x, fs, 1, channel, n0)), ...
                (T + L + floor(rate * (n0 + T + L) - 2)) * up, ...
                'f_resamp, growing delay: output length');
        end

        function testDelayAndPhaseBetweenHydrophones(testCase)
            % replay must keep the delay and the phase between hydrophones,
            % at any start.
            %
            % A constant in phi_hat is a time shift of the output by
            % constant/(2*pi*fc).  The two hydrophones here share one tap
            % and one drift, but the phi_hat of the second is larger by
            % 2*pi*fc*tau, so its output leads the first by tau, 1 ms and
            % 1 rad of the carrier.  replay takes the drift relative to the
            % starting sample; with one reference per hydrophone it removed
            % the constant, and with it the delay and the phase between the
            % two.  The reference is taken over every hydrophone in the
            % file, so the first hydrophone replayed alone lags the second
            % in the same way.  The drift lowers the tone to fc*(1 - rate),
            % which is the frequency that sets the phase.

            fs = 96e3; fc = 13e3; fs_delay = 8e3; rate = 2e-3;
            tau = 1e-3 + 1 / (2 * pi * fc);
            phase = angle(exp(2j * pi * fc * (1 - rate) * tau));
            channel = drift_channel(fc, fs_delay, 400, 64, rate);
            channel.h_hat = repmat(channel.h_hat, 1, 2);
            channel.phi_hat = [channel.phi_hat; channel.phi_hat + 2 * pi * fc * tau];
            x = cos(2 * pi * fc * (0:0.1*fs-1).' / fs);

            for n0 = [1, 15 * fs_delay + 1]
                both = hilbert(replay(x, fs, 1:2, channel, n0));
                alone = hilbert(replay(x, fs, 1, channel, n0));
                n = min(size(both, 1), size(alone, 1));
                [r, lags] = xcorr(abs(both(:, 1)), abs(both(:, 2)));
                [~, k] = max(r);
                testCase.verifyEqual(lags(k), tau * fs, 'AbsTol', 2, ...
                    sprintf(['Start %d: the delay between the two ', ...
                    'hydrophones is lost.'], n0));
                testCase.verifyEqual(angle(both(:, 1)' * both(:, 2)), phase, ...
                    'AbsTol', 0.02, sprintf(['Start %d: the phase between ', ...
                    'the two hydrophones is lost.'], n0));
                testCase.verifyEqual(angle(alone(1:n)' * both(1:n, 2)), phase, ...
                    'AbsTol', 0.02, sprintf(['Start %d: a hydrophone ', ...
                    'replayed alone is shifted against the array.'], n0));
            end
        end

        function testStartEqualsLeadingZeros(testCase)
            % A replay from sample `start` must equal a replay from sample 1
            % of the same input preceded by zeros, on every hydrophone, once
            % both hydrophones are moved by the same whole number of
            % samples.
            %
            % phi_hat is reinserted as it is, and only the output window
            % moves.  The delay of the first hydrophone here shrinks by 4 ms
            % per second, so 15 s in it leads the second, which does not
            % drift, by 60 ms, and by 0.24 ms less at the time it arrives
            % than at the time the replay starts.  A drift taken relative to
            % its value at the starting sample put the second hydrophone
            % that 0.24 ms off.  fs is not a multiple of fs_delay, so the
            % window, which starts a whole number of samples of fs_delay
            % from the input, also has to land on the sampling grid of the
            % input.  The input has silence at both ends so that neither
            % replay cuts the ringing of the resampler.

            fs = 44.1e3; fc = 13e3; fs_delay = 8e3;
            channel = drift_channel(fc, fs_delay, 400, 64, -4e-3);
            channel.h_hat = repmat(channel.h_hat, 1, 2);
            channel.phi_hat = [channel.phi_hat; zeros(size(channel.phi_hat))];
            n0 = 15 * fs_delay + 1;
            quiet = zeros(0.01 * fs, 1);
            x = [quiet; randn(0.1 * fs, 1); quiet];

            late = replay(x, fs, 1:2, channel, n0);
            whole = replay([zeros((n0 - 1) * fs / fs_delay, 1); x], ...
                fs, 1:2, channel, 1);
            whole = [whole; zeros(size(late))];
            [r, lags] = xcorr(whole(:, 1), late(:, 1));
            [~, k] = max(r);
            for m = 1:2
                same = whole(lags(k) + (1:size(late, 1)), m);
                testCase.verifyLessThan(norm(late(:, m) - same) / norm(same), ...
                    1e-6, sprintf(['Hydrophone %d: a replay from a late ', ...
                    'start differs from one with zeros in front.'], m));
            end
        end

        function testStartEqualsLeadingZerosOnArray(testCase, motion)
            % The same must hold on every hydrophone of an array in which
            % each moves at its own speed, and a hydrophone must come out
            % the same whichever others are replayed with it.  It must hold
            % whether the speeds are steady, grow from rest at a constant
            % acceleration, or sway: phi_hat accumulates over the record,
            % and only a phase that is not a ramp shows whether replay reads
            % it at the right time.
            %
            % The delays of the six hydrophones here change by -4 to 3 ms
            % per second.  15 s in, the first leads by 60 ms and the second
            % lags by 45 ms at a steady or a swaying speed, and by half as
            % much when the speeds grow from rest.  The window starts where
            % the first arrives and has room for the second, so the replay
            % with zeros in front must hold nothing outside it.  The delay
            % of the second grows throughout, so both replays make room for
            % the same delay, the one at the time its last sample arrives,
            % and must end at the same sample.  Hydrophones 5 and 3 neither
            % lead nor lag the most.  Replayed alone, and in that order,
            % they must still take their window from the whole array.

            fs = 44.1e3; fc = 13e3; fs_delay = 8e3;
            rates = [-4, 3, 0, -1, 2, -2.5] * 1e-3;
            M = numel(rates);
            channel = drift_channel(fc, fs_delay, 400, 64, 0);
            channel.h_hat = repmat(channel.h_hat, 1, M);
            t = (0:size(channel.phi_hat, 2) - 1) / fs_delay;
            channel.phi_hat = -2 * pi * fc * drift_of(motion, rates.', t);
            n0 = 15 * fs_delay + 1;
            quiet = zeros(0.01 * fs, 1);
            x = [quiet; randn(0.1 * fs, 1); quiet];

            late = replay(x, fs, 1:M, channel, n0);
            whole = replay([zeros((n0 - 1) * fs / fs_delay, 1); x], ...
                fs, 1:M, channel, 1);
            last = size(whole, 1);
            whole = [whole; zeros(size(late))];
            [r, lags] = xcorr(whole(:, 1), late(:, 1));
            [~, k] = max(r);
            inside = lags(k) + (1:size(late, 1));
            testCase.verifyEqual(inside(end), last, ...
                'The two replays do not end at the same sample.');
            outside = whole;
            outside(inside, :) = [];
            for m = 1:M
                same = whole(inside, m);
                testCase.verifyLessThan(norm(late(:, m) - same) / norm(same), ...
                    1e-6, sprintf(['Hydrophone %d: a replay from a late ', ...
                    'start differs from one with zeros in front.'], m));
                testCase.verifyLessThan(norm(outside(:, m)) / norm(same), ...
                    1e-6, sprintf(['Hydrophone %d: the output window ', ...
                    'leaves part of the signal out.'], m));
            end

            pick = [5, 3];
            alone = replay(x, fs, pick, channel, n0);
            n = size(alone, 1);
            testCase.verifyLessThan(n, size(late, 1), ...
                'Hydrophones 5 and 3 need less room than the whole array.');
            testCase.verifyLessThan( ...
                norm(alone - late(1:n, pick)) / norm(alone), 1e-6, ...
                'Hydrophones replayed alone differ from the same ones in the array.');
        end

        function testMatchesTheFormatEquations(testCase, tracking, motion)
            % Late in a record, the output must be the signal that the
            % equations of the file format give, with every sample of the
            % phase and every snapshot of h_hat taken at its own instant:
            % phi_hat(:, n) or theta_hat(:, n) at (n - 1)/fs_delay,
            % h_hat(:, :, 1+i) at i/fs_time, and the first sample of the
            % input at (start - 1)/fs_delay.
            %
            % The input is three tones under a smooth window and the channel
            % is one tap whose gain turns at 0.3 Hz, so the equations have a
            % closed form.  The receiver closes at 4.5 m/s, then recedes at
            % 3 m/s: steadily, from rest at a constant acceleration, or with
            % a sway.  With phi_hat the output may start a whole number of
            % samples from the input, and it must hold the whole signal.
            % With theta_hat it starts with the input.
            %
            % The resampling filters ripple by 0.2 % in the band, which
            % limits the match.  A phase taken one sample late differs by
            % 1.5 % or more at these speeds, and h_hat taken one snapshot
            % late by 9 %.

            fs = 44.1e3; fc = 13e3; fs_delay = 8e3; L = 64;
            n0 = 15 * fs_delay + 1;
            t_start = (n0 - 1) / fs_delay;
            gain = @(t) exp(2j * pi * 0.3 * t);
            T_x = 0.1;
            u = @(s) (s > 0 & s < T_x) .* sin(pi * s / T_x).^2 ...
                .* (exp(-2j * pi * 310 * s) + 0.7j * exp(2j * pi * 90 * s) ...
                - 0.5 * exp(2j * pi * 420 * s));
            s = (0:T_x * fs - 1).' / fs;
            x = real(u(s) .* exp(2j * pi * fc * s));

            for rate = [-3e-3, 2e-3]
                drift = @(t) drift_of(motion, rate, t);
                channel = drift_channel(fc, fs_delay, 400, L, 0);
                t = (0:size(channel.phi_hat, 2) - 1) / fs_delay;
                channel = rmfield(channel, 'phi_hat');
                channel.(tracking) = -2 * pi * fc * drift(t);
                N_time = size(channel.h_hat, 3);
                channel.h_hat(L/2, 1, :) = gain((0:N_time-1) / channel.params.fs_time);

                y = replay(x, fs, 1, channel, n0);

                % The equations, at the times s from the first input sample,
                % on the sampling grid of the input.
                margin = 0.1 * fs;
                s = (-margin:size(y, 1) + margin).' / fs;
                if strcmp(tracking, 'phi_hat')
                    % What was sent at `shifted` arrives at shifted + drift:
                    % solve shifted + drift(t_start + shifted) = s.  Each
                    % pass brings it more than 100 times closer.
                    shifted = s;
                    for pass = 1:5
                        shifted = s - drift(t_start + shifted);
                    end
                else
                    shifted = s;
                end
                expected = real(gain(t_start + shifted) ...
                    .* u(shifted - (L / 2 - 1) / fs_delay) ...
                    .* exp(2j * pi * fc * (s - drift(t_start + shifted))));

                [r, lags] = xcorr(expected, y);
                [~, k] = max(r);
                inside = lags(k) + (1:size(y, 1));
                same = expected(inside);
                outside = expected;
                outside(inside) = [];
                label = sprintf('%s, %s, %+g ms/s: ', tracking, motion, rate * 1e3);
                testCase.verifyLessThan(norm(y - same) / norm(same), 5e-3, ...
                    [label, 'the output differs from the equations.']);
                testCase.verifyLessThan(norm(outside) / norm(same), 5e-3, ...
                    [label, 'the output leaves part of the signal out.']);
                if strcmp(tracking, 'theta_hat')
                    testCase.verifyEqual(lags(k), margin, ...
                        [label, 'the output does not start with the input.']);
                end
            end
        end

        function testPhaseFollowsTheFormatEquations(testCase, tracking, motion)
            % Through a long signal, the phase of the output must stay
            % within a milliradian of the phase that the equations of the
            % file format give.
            %
            % testMatchesTheFormatEquations compares waveforms, and the
            % ripple of the resampling filters limits it to 0.5 %.  The
            % phase of a tone does not see that ripple, so it shows an index
            % that is off by one where the waveform does not.  A 2 s tone at
            % the carrier goes through one tap whose gain turns at 0.3 Hz,
            % 15 s into the record, while the receiver closes at 4.5 m/s:
            % steadily, from rest at a constant acceleration, or with a
            % sway.  The phase is compared where the tone is at full
            % amplitude.
            %
            % The phase stays within 0.3 mrad.  A phase read one sample late
            % is off by 6.8 mrad for each m/s of speed, 5 mrad or more here,
            % and h_hat read one snapshot late by 94 mrad.

            fs = 44.1e3; fc = 13e3; fs_delay = 8e3; L = 64; rate = -3e-3;
            n0 = 15 * fs_delay + 1;
            t_start = (n0 - 1) / fs_delay;
            tau0 = (L / 2 - 1) / fs_delay;
            gain = @(t) exp(2j * pi * 0.3 * t);
            T_x = 2;
            u = @(s) sin(pi / 2 * min(max(min(s, T_x - s) / 0.05, 0), 1)).^2;
            s = (0:T_x * fs - 1).' / fs;
            x = u(s) .* cos(2 * pi * fc * s);

            drift = @(t) drift_of(motion, rate, t);
            channel = drift_channel(fc, fs_delay, 400, L, 0);
            t = (0:size(channel.phi_hat, 2) - 1) / fs_delay;
            channel = rmfield(channel, 'phi_hat');
            channel.(tracking) = -2 * pi * fc * drift(t);
            N_time = size(channel.h_hat, 3);
            channel.h_hat(L/2, 1, :) = gain((0:N_time-1) / channel.params.fs_time);

            y = replay(x, fs, 1, channel, n0);

            % The equations, at the times s from the first input sample, on
            % the sampling grid of the input.
            margin = 0.1 * fs;
            s = (-margin:size(y, 1) + margin).' / fs;
            if strcmp(tracking, 'phi_hat')
                % What was sent at `shifted` arrives at shifted + drift.
                shifted = s;
                for pass = 1:5
                    shifted = s - drift(t_start + shifted);
                end
            else
                shifted = s;
            end
            expected = gain(t_start + shifted) .* u(shifted - tau0) ...
                .* exp(2j * pi * fc * (s - drift(t_start + shifted)));

            [r, lags] = xcorr(real(expected), y);
            [~, k] = max(r);
            inside = lags(k) + (1:size(y, 1)).';
            turn = angle(hilbert(y) .* conj(expected(inside)));
            % Away from the ramps of the tone and the ends of the output.
            flat = u(shifted(inside) - tau0 - 0.1) == 1 ...
                & u(shifted(inside) - tau0 + 0.1) == 1;
            testCase.verifyGreaterThan(nnz(flat), 1.5 * fs, ...
                'The tone at full amplitude is not in the output.');
            testCase.verifyLessThan(max(abs(turn(flat))), 1e-3, ...
                sprintf(['%s, %s: the phase of the output leaves the phase ', ...
                'of the equations.'], tracking, motion));
        end

        function testPhiHatRampEqualsFResamp(testCase)
            % phi_hat is a resampling factor that changes with time: est.m
            % reads the recording at t - phi_hat(t)/(2*pi*fc), so at each
            % instant it resamples by 1 - phi_hat'(t)/(2*pi*fc).  The ramp
            % phi_hat = 2*pi*fc*(1 - f)*t is then the constant factor f, and
            % replay applies f_resamp = f as that ramp, so the two outputs
            % are the same from any start.
            %
            % The reference for f_resamp is the output without it, resampled
            % by f with resample, alone and after a theta_hat and a phi_hat
            % that wobble.  A 2 s sweep over 3 kHz goes through three taps,
            % from the start of the record, at 15 m/s in each direction.
            % The outputs differ from the reference by 0.15 %, the spline
            % against the filter of resample.

            fs = 48e3; fc = 12e3; fs_delay = 10e3; fs_time = 20; L = 64; N_time = 100;
            channel = struct('version', 1.0);
            channel.params = struct('fs_delay', fs_delay, 'fs_time', fs_time, 'fc', fc);
            channel.h_hat = zeros(L, 1, N_time);
            channel.h_hat([8, 21, 40], 1, :) = repmat([1; -0.5; 0.3j], 1, 1, N_time);
            t = (0:N_time/fs_time*fs_delay - 1) / fs_delay;
            s = (0:2*fs-1).' / fs;
            x = cos(2 * pi * ((fc - 1500) * s + 750 * s.^2)) .* hann(2*fs);
            wobble = 2 * pi * fc * 2e-4 * sin(2 * pi * t / 1.5);
            with_theta = channel; with_theta.theta_hat = wobble;
            with_phi = channel; with_phi.phi_hat = wobble;
            names = {'no tracking', 'theta_hat', 'phi_hat'};

            for f = [1.01, 0.99]
                [p, q] = rat(f);
                bases = {channel, with_theta, with_phi};
                for k = 1:3
                    bulk = bases{k};
                    bulk.f_resamp = f;
                    y = replay(x, fs, 1, bulk, 1);
                    expected = resample(replay(x, fs, 1, bases{k}, 1), p, q);
                    n = min(numel(y), numel(expected));
                    testCase.verifyLessThan(norm(y(1:n) - expected(1:n)) / norm(expected), 5e-3, ...
                        sprintf('f = %g, %s: f_resamp does not resample the output by f.', f, names{k}));
                end

                bulk = channel;
                bulk.f_resamp = f;
                ramp = channel;
                ramp.phi_hat = 2 * pi * fc * (1 - f) * t;
                for start = [1, 700]
                    testCase.verifyEqual(replay(x, fs, 1, ramp, start), replay(x, fs, 1, bulk, start), ...
                        'AbsTol', 1e-9, sprintf(['f = %g, start = %d: the ramp of phi_hat does ', ...
                        'not give the output of f_resamp.'], f, start));
                end
            end
        end

        function testFResampIsExact(testCase)
            % f_resamp = f stretches the output by f from the start of the
            % record: what the file holds at s arrives at f*s.  Through a
            % single tap the output is then the input read at t/f.  The
            % factor here is no ratio of small numbers, and the sweep is
            % 25 s into the record.  rat(f) is 801/800, which the output was
            % resampled by before Dec. 10, 2026: that put the sweep 20 us
            % late, a quarter of a cycle of the carrier, and the error was
            % above 100 %.

            fs = 48e3; fc = 12e3; fs_delay = 10e3; fs_time = 20; L = 8; N_time = 600;
            channel = struct('version', 1.0);
            channel.params = struct('fs_delay', fs_delay, 'fs_time', fs_time, 'fc', fc);
            channel.h_hat = zeros(L, 1, N_time);
            channel.h_hat(1, 1, :) = 1;
            channel.f_resamp = 1 + 1 / 800.5;
            sweep = @(s) (s > 0 & s < 2) .* sin(pi * s / 2).^2 ...
                .* cos(2 * pi * ((fc - 1500) * s + 750 * s.^2));

            y = replay(sweep((0:28*fs-1).' / fs - 25), fs, 1, channel, 1);
            expected = sweep((0:numel(y)-1).' / fs / channel.f_resamp - 25);
            testCase.verifyLessThan(norm(y - expected) / norm(expected), 5e-3, ...
                'f_resamp does not stretch the output by its exact factor.');
        end

        function testSignedSpeedAndAcceleration(testCase)
            % A source moves away from the receiver at v0 + a*(t - t0) m/s,
            % with v0 = +-10 m/s and a = +-3 m/s^2, so its delay is tau(s)
            % and what the file holds at s arrives at f*(s + tau(s)) with
            % f_resamp = f.  Through a single tap the output is then the
            % input read at the inverse of that instant.  The replay starts
            % t0 = 4 s into the record, where phi_hat is -427 to +427
            % samples, and the output must hold the whole packet, also
            % when phi_hat is negative and the delay grows.  The factors
            % are none, 1.0000015, 0.9999915 and 1/1.0007.  rat gives
            % 666668/666667 and 117646/117647 for the two near 1, which
            % resample refuses; the output was resampled by rat(f) before
            % Dec. 10, 2026.

            fs = 48e3; fc = 12e3; fs_delay = 10e3; fs_time = 20; L = 8; N_time = 140; t0 = 4;
            channel = struct('version', 1.0);
            channel.params = struct('fs_delay', fs_delay, 'fs_time', fs_time, 'fc', fc);
            channel.h_hat = zeros(L, 1, N_time);
            channel.h_hat(1, 1, :) = 1;
            t = (0:N_time * fs_delay / fs_time - 1) / fs_delay;
            sweep = @(w) (w > 0 & w < 2) .* sin(pi * w / 2).^2 ...
                .* cos(2 * pi * ((fc - 1500) * w + 750 * w.^2));
            x = sweep((0:2*fs-1).' / fs);
            start = t0 * fs_delay + 1;
            [p, q] = rat(fs_delay / fs);

            for motion = [10 3; 10 -3; -10 3; -10 -3].'
                v0 = motion(1); a = motion(2);
                tau = @(s) (v0 * s + a * ((s - t0).^2 - t0^2) / 2) / testCase.c;
                channel.phi_hat = -2 * pi * fc * tau(t);
                for f = [1, 1.0000015, 0.9999915, 1/1.0007]
                    bulk = channel;
                    if f ~= 1
                        bulk.f_resamp = f;
                    end
                    y = replay(x, fs, 1, bulk, start);

                    % The output starts where the packet arrives, rounded
                    % up to a whole sample of fs_delay and then of fs.
                    lead = ceil((t0 - f * (t0 + tau(t0))) * fs_delay);
                    u = t0 + ((0:numel(y)-1).' - ceil(lead * q / p)) / fs;
                    % Solve f*(s + tau(s)) = u for w = s - t0.
                    A = a / (2 * testCase.c); B = 1 + v0 / testCase.c; C = t0 + tau(t0) - u / f;
                    expected = sweep(-2 * C ./ (B + sqrt(B^2 - 4 * A * C)));

                    label = sprintf('v0 = %+d m/s, a = %+d m/s^2, f = %.10g', v0, a, f);
                    testCase.verifyLessThan(norm(y - expected) / norm(expected), 5e-3, ...
                        sprintf('%s: the output is not the input read where it arrives.', label));
                    testCase.verifyLessThanOrEqual(u(1), f * (t0 + tau(t0)), ...
                        sprintf('%s: the output starts after the packet arrives.', label));
                    testCase.verifyGreaterThan(u(end), f * (t0 + 2 + tau(t0 + 2)), ...
                        sprintf('%s: the output ends before the end of the packet arrives.', label));
                end
            end
        end

        function testVectorFResamp(testCase)
            % f_resamp may hold one factor per hydrophone.  Each column of the
            % output must then equal a replay through that hydrophone alone
            % with its factor as a scalar.  The output starts where the
            % hydrophone that leads in the file arrives, so the replay alone
            % starts a whole number of samples later, and the column is
            % compared from there.  A vector of equal factors must give the
            % same output as the scalar, and array_index must pick the
            % factors of the hydrophones it selects, in its order.

            fs = 48e3; start = testCase.start;
            fc = 12e3; fs_delay = 10e3; fs_time = 20; L = 64; N_time = 100;
            M = 3;
            h_hat = zeros(L, M, N_time);
            h_hat(10, 1, :) = 1;
            h_hat([12, 30], 2, :) = repmat([0.8; 0.4j], 1, 1, N_time);
            h_hat([8, 21, 40], 3, :) = repmat([1; -0.5; 0.3j], 1, 1, N_time);
            channel = struct();
            channel.h_hat = h_hat;
            channel.version = 1.0;
            channel.params = struct('fs_delay', fs_delay, 'fs_time', fs_time, 'fc', fc);
            t = (0:N_time/fs_time*fs_delay - 1) / fs_delay;
            channel.phi_hat = repmat(-2 * pi * fc * 1e-4 * t, M, 1);

            x = cos(2 * pi * fc * (0:0.5*fs-1).' / fs) .* hann(0.5*fs);
            f_resamp = 1 ./ (1 + [2e-3; -1e-3; 4e-3]);

            % Each column against a single-hydrophone, scalar-factor replay.
            channel.f_resamp = f_resamp;
            for index = {1:M, [3, 1]}
                array_index = index{1};
                r = replay(x, fs, array_index, channel, start);
                for k = 1:numel(array_index)
                    m = array_index(k);
                    single = channel;
                    single.h_hat = channel.h_hat(:, m, :);
                    single.phi_hat = channel.phi_hat(m, :);
                    single.f_resamp = f_resamp(m);
                    r_m = replay(x, fs, 1, single, start);
                    n = min(numel(r_m), size(r, 1)) - 40;
                    err = min(arrayfun(@(d) max(abs(r(d+(1:n), k) - r_m(1:n))), 0:40)) ...
                        / max(abs(r_m));
                    testCase.verifyLessThan(err, 1e-10, sprintf(['Column %d ', ...
                        '(hydrophone %d) of replay(..., %s, ...) differs from ', ...
                        'hydrophone %d replayed alone with f_resamp = %.6f ', ...
                        '(relative err = %.2e).'], k, m, mat2str(array_index), ...
                        m, f_resamp(m), err));
                end
            end

            % Equal factors as a row vector give the scalar result.
            channel.f_resamp = f_resamp(1);
            r_scalar = replay(x, fs, 1:M, channel, start);
            channel.f_resamp = repmat(f_resamp(1), 1, M);
            r_vector = replay(x, fs, 1:M, channel, start);
            testCase.verifyEqual(size(r_vector), size(r_scalar));
            testCase.verifyLessThan(max(abs(r_vector - r_scalar), [], 'all') ...
                / max(abs(r_scalar), [], 'all'), 1e-12, ...
                'A vector of equal factors differs from the scalar factor.');
        end

        function testVectorFResampSharedCIR(testCase)
            % Three hydrophones share one static CIR and differ only in
            % f_resamp, so any difference between their outputs comes from
            % f_resamp alone.  replay stretches column m in time by
            % f_resamp(m): two events D seconds apart come out f_resamp(m)*D
            % apart.
            %
            % The input is two short bursts at fc, D seconds apart.  The test
            % checks each column's burst spacing against the factor, and the
            % figure shows it: on the left the whole column; on the right the
            % second burst, with where it falls without f_resamp (dashed), D
            % after the first, and how far f_resamp moves it.

            fs = 48e3; start = testCase.start;
            fc = 12e3; fs_delay = 8e3; fs_time = 20; L = 64; N_time = 100;
            M = 3;
            taps = zeros(L, 1);
            taps([10, 18, 30]) = [1; 0.5 - 0.3j; 0.25j];
            channel = struct();
            channel.h_hat = repmat(taps, [1, M, N_time]);
            channel.version = 1.0;
            channel.params = struct('fs_delay', fs_delay, 'fs_time', fs_time, 'fc', fc);

            % Two 2-ms bursts, D = 0.4 s apart, in 0.5 s of input.
            b = 2e-3 * fs;
            burst = cos(2 * pi * fc * (0:b-1).' / fs) .* hann(b);
            x = zeros(0.5 * fs, 1);
            n1 = 0.05 * fs; D = 0.4;
            x(n1 + (1:b)) = burst;
            x(n1 + D * fs + (1:b)) = burst;

            % Without f_resamp, as the reference.
            r0 = replay(x, fs, 1, channel, start);
            q0 = burst_peaks(r0);

            excess = [1e-2; -1e-2; -3e-2];               % 1/f_resamp - 1
            f_resamp = 1 ./ (1 + excess);
            channel.f_resamp = f_resamp;
            r = replay(x, fs, 1:M, channel, start);

            figure('Name', 'vector_f_resamp_replay');
            for m = 1:M
                q = burst_peaks(r(:, m));
                testCase.verifyLessThan(abs(diff(q) - diff(q0) * f_resamp(m)), 2, ...
                    sprintf(['Hydrophone %d: the bursts are %d samples apart, ', ...
                    'not f_resamp * %d = %.1f.'], m, diff(q), diff(q0), ...
                    diff(q0) * f_resamp(m)));

                env = abs(hilbert(r(:, m)));
                env = env / max(env);
                t = (0:numel(env) - 1).' / fs;

                % Whole column.
                subplot(M, 2, 2*m - 1);
                plot(t, env);
                xlim([0, size(r, 1) / fs * 1.02]); ylim([0, 1.1]);
                ylabel('|r|'); grid on;
                title(sprintf('Hydrophone %d: f_{resamp} = 1/(1%+.0e)', m, excess(m)));
                if m == M, xlabel('Time [s]'); end

                % Second burst, D after the first (dashed) and with f_resamp.
                at0 = q(1) + diff(q0);
                subplot(M, 2, 2*m);
                plot(t * 1e3, env); hold on;
                xline(at0 / fs * 1e3, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5);
                xline(q(2) / fs * 1e3, 'r-');
                shift = (q(2) - at0) / fs * 1e3;
                plot([at0, q(2)] / fs * 1e3, [1.05, 1.05], 'r-', 'LineWidth', 2);
                text((at0 + q(2)) / 2 / fs * 1e3, 0.85, ...
                    sprintf('%+.2f ms', shift), 'Color', 'r', ...
                    'HorizontalAlignment', 'center', 'FontWeight', 'bold');
                xlim(at0 / fs * 1e3 + [-8, 20]); ylim([0, 1.15]);
                grid on;
                title(sprintf('Second burst moves by %+.2f ms', shift));
                if m == M, xlabel('Time [ms]'); end
            end
            sgtitle(['Same CIR, different f_{resamp}: each column is stretched ', ...
                'by its own factor (dashed: without f_{resamp})']);
        end

        function testFResampLengthChecked(testCase)
            % A vector f_resamp must have one factor per hydrophone in the
            % file, whatever array_index selects.
            channel = drift_channel(13e3, 8e3, 40, 64, 1e-4);
            channel.h_hat = repmat(channel.h_hat, 1, 3, 1);
            channel.phi_hat = repmat(channel.phi_hat, 3, 1);
            channel.f_resamp = [1, 1];
            x = randn(0.1 * 96e3, 1);
            testCase.verifyError(@() replay(x, 96e3, 1, channel, 1001), ...
                'replay:invalidFResamp');
            channel.f_resamp = [1, -1, 1];
            testCase.verifyError(@() replay(x, 96e3, 1, channel, 1001), ...
                'replay:invalidFResamp');
        end

        function testRandomStartStaysInRange(testCase)
            % Without a start, replay draws one at random.  With the input
            % nearly as long as the channel allows, the valid starts are a
            % handful of samples, so a draw past the last one reads beyond
            % phi_hat or h_hat and errors, and one that fell short of the
            % first would too.

            fs = 96e3; fc = 13e3; fs_delay = 8e3; fs_time = 20; L = 64;
            N_time = 40;                                % 2 s of channel
            channel = drift_channel(fc, fs_delay, N_time, L, 2e-3);
            T_max = N_time / fs_time * fs_delay;
            T = T_max - L - 5;                          % a few valid starts
            x = randn(T * fs / fs_delay, 1);
            for k = 1:200
                y = replay(x, fs, 1, channel);
                testCase.verifyTrue(all(isfinite(y)), 'non-finite output');
            end
        end

    end
end


%% Helpers

function peaks = burst_peaks(r)
% Sample indices of the two burst peaks in R, one in each half of it.
env = abs(hilbert(r));
half = round(numel(env) / 2);
[~, p1] = max(env(1:half));
[~, p2] = max(env(half+1:end));
peaks = [p1, p2 + half];
end

function channel = drift_channel(fc, fs_delay, N_time, L, rate)
% A single-tap channel whose delay drifts at RATE seconds per second, held
% as phi_hat = -2*pi*fc*rate*t, with fs_time = 20 Hz.
fs_time = 20;
h_hat = zeros(L, 1, N_time);
h_hat(L/2, 1, :) = 1;
channel = struct();
channel.h_hat = h_hat;
channel.version = 1.0;
channel.params = struct('fs_delay', fs_delay, 'fs_time', fs_time, 'fc', fc);
t = (0:N_time/fs_time*fs_delay - 1) / fs_delay;
channel.phi_hat = -2 * pi * fc * rate * t;
end

function delay = drift_of(motion, rate, t)
% The delay drift [s] at the times T of a receiver whose delay changes by
% RATE seconds per second: steadily, from rest at a constant acceleration
% that reaches that speed at 15 s, or steadily with a sway of 2.5 ms/s
% twice a second.
switch motion
    case 'steady'
        delay = rate * t;
    case 'accelerating'
        delay = rate * t.^2 / 30;
    case 'varying'
        delay = rate * t + 2e-4 * (1 - cos(4 * pi * t));
end
end

function h = place_taps(L, M, delays, gains, Tmp, fs_delay)
h = zeros(L, M);
subs = round((delays + 0.2*Tmp) * fs_delay);
valid = (subs >= 1) & (subs <= L);
col_offset = (0:M-1) * L;
for m = 1:M
    v = valid(:, m);
    h(subs(v, m) + col_offset(m)) = gains(v, m);
end
end


function v_out = compensate_doppler(v_in, fs, fc, fs_delay, phi_field, start)
N = length(v_in);
t_rx = (0:N-1).' / fs;

t_phi = (0:length(phi_field)-1) / fs_delay;
t_abs = t_rx + (start - 1) / fs_delay;

phi_rx = interp1(t_phi, phi_field, t_abs, 'spline');
phi_rx = phi_rx - phi_rx(1);

dtau = -phi_rx / (2*pi*fc);

v_comp = v_in .* exp(-1j * phi_rx);
v_out = interp1(t_rx, v_comp, t_rx + dtau, 'spline', 0);
end


function samples = randsamples(population, num)
rand_index = randperm(length(population));
samples = population(rand_index(1:num));
end
