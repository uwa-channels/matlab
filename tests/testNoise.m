classdef testNoise < matlab.unittest.TestCase
    % TESTNOISE Unit tests for noisegen.m
    %
    % Tests three noise generation modes:
    %   Option 1: Independent pink Gaussian noise (17 dB/decade).
    %             Invoked with nargin == 2.
    %   Option 2: Colored, spatially-correlated Gaussian noise
    %             (alpha = 2, beta mixing coefficients).
    %   Option 3: Impulsive (alpha-stable) noise
    %             (alpha < 2, beta mixing coefficients).
    %
    % Options 2 and 3 share a unified noise struct with fields:
    %   Fs, R, alpha, beta, fc, version.
    % The stability index alpha determines the distribution:
    %   alpha == 2  => Gaussian (stabrnd reduces to Box-Muller).
    %   alpha <  2  => Symmetric alpha-stable (impulsive).
    % The beta mixing coefficients encode both the bandpass spectral
    % shaping and the per-channel power scaling: they are normalized so
    % the per-channel pseudo-powers (2*c^2, the alpha-stable scale
    % measure that reduces to the variance when alpha = 2) sum to the
    % channel count, while each channel keeps its own power relative to
    % the others, as in the released noise files.
    %
    % The synthetic noise struct is modeled on real experimental
    % data (12-element ULA, 65 mixing taps, Fs=39062.5 Hz,
    % fc=13 kHz, R~4.9 kHz).  The beta mixing matrix is
    % constructed as a bandpass FIR with exponential spatial decay.
    %
    % Other m-files required: noisegen.m
    % Subfunctions: None
    % Toolbox required: Signal Processing Toolbox (for pwelch, bandpass,
    %                   fir1).
    % MAT-files required: None.
    %
    % See also: noisegen.m, replay.m
    %
    % Author: Zhengnan Li, Claude
    % Email : uwa-channels@ofdm.link
    %
    % License: MIT
    %
    % Revision history:
    %   - Feb. 27, 2026: Initial release.
    %   - Mar.  9, 2026: Unified noise struct. Synthetic beta modeled
    %                     on real experimental data.  The tests no longer
    %                     need the Statistics and Machine Learning Toolbox.
    %   - Oct. 15, 2026: Exact mixing checks: transpose, time direction,
    %                     array_index mapping, SaS scale, resampling.
    %   - Oct. 26, 2026: The synthetic beta gives the channels unequal
    %                     powers that sum to M, as the released files do,
    %                     and the scaling tests check that noisegen keeps
    %                     each channel's power.  Removed rms_power.

    properties (Constant)
        fs = 48000;
        N = 500000;        % For spectral / correlation / distribution tests
        N_SHORT = 100000;  % For size, resampling, subset, bandpass tests
    end

    methods (TestMethodSetup)
        function setRandomSeed(~)
            rng(1994);
        end
    end

    methods (Test)

        %% ============================================================
        %  Option 1: Pink Gaussian noise (nargin == 2)
        % =============================================================

        function testOption1_size(testCase)
            % Output size matches input size
            sizes = {[100000, 1], [100000, 4], [50000, 8]};
            for k = 1:length(sizes)
                w = noisegen(sizes{k}, testCase.fs);
                testCase.verifySize(w, sizes{k});
                testCase.verifyTrue(all(isfinite(w), 'all'));
            end
        end

        function testOption1_spectral_slope(testCase)
            % Verify ~17 dB/decade slope of pink noise PSD
            w = noisegen([testCase.N, 1], testCase.fs);
            [pxx, f] = pwelch(w, hann(8192), 4096, 8192, testCase.fs);

            % Fit slope between 100 Hz and 10 kHz
            mask = (f >= 100) & (f <= 10000);
            p = polyfit(log10(f(mask)), 10*log10(pxx(mask)), 1);

            % Plot
            figure('Name', 'Option1_PSD');
            subplot(121);
            plot(log10(f(mask)), 10*log10(pxx(mask)), 'DisplayName', 'Estimated'); hold on;
            plot(log10(f(mask)), polyval(p, log10(f(mask))), 'r--', 'DisplayName', ...
                sprintf('Fit: %.1f dB/dec', p(1)));
            psd_true = -17 * log10(f(mask)/1e3);
            psd_true = psd_true - mean(psd_true) + mean(10*log10(pxx(mask)));
            plot(log10(f(mask)), psd_true, 'k--', 'DisplayName', 'True (-17 dB/dec)');
            xlabel('log_{10}(f)'); ylabel('PSD [dB]');
            title('Pink noise PSD');
            legend; grid on;

            subplot(122);
            histogram(w, 100, 'Normalization', 'pdf');
            xlabel('Amplitude'); ylabel('PDF');
            title('Amplitude distribution');

            % Slope should be approximately -17 dB/decade
            testCase.verifyEqual(p(1), -17, 'RelTol', 0.15, ...
                sprintf('Pink noise slope %.1f dB/decade, expected ~-17', p(1)));
        end

        function testOption1_spatial_independence(testCase)
            % Channels should be independent
            w = noisegen([testCase.N, 4], testCase.fs);
            C = corrcoef(w);
            off_diag = C - eye(4);

            % Cross-correlation should be near zero
            testCase.verifyLessThan(max(abs(off_diag(:))), 0.1, ...
                'Channels are not independent');
        end

        %% ============================================================
        %  Option 2: Gaussian noise via beta mixing (alpha = 2)
        % =============================================================

        function testOption2_size_and_finite(testCase)
            noise = make_noise_struct(2);
            M = size(noise.beta, 1);
            input_size = [testCase.N_SHORT, M];
            w = noisegen(input_size, testCase.fs, 1:M, noise);
            testCase.verifySize(w, input_size);
            testCase.verifyTrue(all(isfinite(w), 'all'));
        end

        function testOption2_spatial_correlation(testCase)
            % Verify that the sample correlation matches the theoretical
            % prediction from the mixing equation:
            %   R_{ii'}(0) = sum_j sum_k beta(i,j,k) * beta(i',j,k)
            % i.e. R(0) = sum_k B_k * B_k^T, then normalize to get C.
            %
            % Bandpass is removed here to isolate the mixing test;
            % the bandpass filter modifies the cross-spectral density
            % non-uniformly across channel pairs, which breaks the
            % simple R = sum B_k B_k^T formula.  Bandpass correctness
            % Bandpass filtering preserves the correlation structure
            % only when all beta(i,j,:) profiles are proportional to
            % the same base FIR.  Setting perturb=0 ensures this.
            % Bandpass correctness is verified in testOption2_bandpass.
            noise = make_noise_struct(2, 0);
            M = size(noise.beta, 1);
            K = size(noise.beta, 3);
            input_size = [testCase.N, M];
            w = noisegen(input_size, testCase.fs, 1:M, noise);

            % --- Theoretical correlation from beta ---
            R_theory = zeros(M);
            for k = 1:K
                Bk = noise.beta(:, :, k);
                R_theory = R_theory + Bk * Bk.';
            end
            d = sqrt(diag(R_theory));
            C_theory = R_theory ./ (d * d.');

            % --- Sample correlation ---
            C_sample = corrcoef(w);

            % --- Plot ---
            figure('Name', 'Option2_correlation');

            subplot(221); hold on;
            for m = 1:M
                [pxx, f] = pwelch(w(:, m), hann(8192), 4096, 8192, testCase.fs);
                plot(f/1e3, 10*log10(pxx), 'DisplayName', sprintf('Ch %d', m));
            end
            xlabel('Frequency [kHz]'); ylabel('PSD [dB]');
            title('Estimated PSD'); legend('Location', 'best'); grid on;

            subplot(222);
            imagesc(C_theory); colorbar; axis square;
            title('Theoretical C'); xlabel('Channel'); ylabel('Channel');

            subplot(223);
            imagesc(C_sample); colorbar; axis square;
            title('Sample C'); xlabel('Channel'); ylabel('Channel');

            subplot(224);
            imagesc(C_sample - C_theory); colorbar; axis square;
            title('Error (sample - theory)'); xlabel('Channel'); ylabel('Channel');

            err = max(abs(C_sample(:) - C_theory(:)));
            sgtitle(sprintf('Gaussian mixing: max |error| = %.4f', err));

            % Max absolute error should be small
            testCase.verifyLessThan(err, 0.05, ...
                sprintf('Correlation mismatch: max |error| = %.4f', err));
        end

        function testOption2_identity_beta_independence(testCase)
            % Identity mixing should yield independent channels
            M = 12;
            noise = make_noise_struct(2);
            noise.beta = repmat(eye(M), [1, 1, 65]);

            input_size = [testCase.N_SHORT, M];
            w = noisegen(input_size, testCase.fs, 1:M, noise);
            C = corrcoef(w);
            off_diag = C - eye(M);

            testCase.verifyLessThan(max(abs(off_diag(:))), 0.1, ...
                'Diagonal-only beta should produce independent channels');
        end

        function testOption2_resampling(testCase)
            % Correct output length when fs != noise.Fs
            noise = make_noise_struct(2);
            M = size(noise.beta, 1);
            input_size = [testCase.N_SHORT, M];
            w = noisegen(input_size, testCase.fs, 1:M, noise);
            testCase.verifySize(w, input_size);
        end

        function testOption2_array_index_subset(testCase)
            % Using a subset of array indices
            noise = make_noise_struct(2);
            array_index = [2, 6, 10];
            input_size = [100000, length(array_index)];
            w = noisegen(input_size, testCase.fs, array_index, noise);
            testCase.verifySize(w, input_size);
            testCase.verifyTrue(all(isfinite(w), 'all'));
        end

        function testOption2_rms_scaling(testCase)
            % Scaling is controlled by the beta mixing coefficients, which are
            % normalized so the channel powers sum to the number of channels.
            % noisegen must not rescale them: each channel keeps the power its
            % row of beta gives it, sum over j and k of beta(i, j, k)^2.
            noise = make_noise_struct(2);
            M = size(noise.beta, 1);
            input_size = [testCase.N, M];
            w = noisegen(input_size, testCase.fs, 1:M, noise);

            total_var = sum(var(w));   % expect ~M
            expected = sum(sum(noise.beta.^2, 3), 2).';

            testCase.verifyEqual(total_var, M, 'RelTol', 0.15, ...
                sprintf('sum(var) = %.2f, expected ~%d', total_var, M));
            testCase.verifyEqual(var(w), expected, 'RelTol', 0.1, ...
                'noisegen should keep the per-channel powers set by beta');
        end

        function testOption2_bandpass(testCase)
            % Verify bandpass filtering
            noise = make_noise_struct(2);
            fc = noise.fc;
            R = noise.R;

            input_size = [testCase.N_SHORT, 2];
            w = noisegen(input_size, testCase.fs, [1, 2], noise);

            [pxx, f] = pwelch(w(:, 1), hann(8192), 4096, 8192, testCase.fs);
            pxx_dB = 10*log10(pxx);

            in_band = (f >= fc - R/2) & (f <= fc + R/2);
            out_low = (f >= 100) & (f <= fc - R);
            out_high = (f >= fc + R) & (f <= testCase.fs/2 - 100);

            psd_in = mean(pxx_dB(in_band));
            psd_out = mean(pxx_dB(out_low | out_high));

            % Plot
            figure('Name', 'Option2_bandpass');
            plot(f/1e3, pxx_dB); hold on;
            xline((fc - R/2)/1e3, 'r--'); xline((fc + R/2)/1e3, 'r--');
            xlabel('Frequency [kHz]'); ylabel('PSD [dB]');
            title(sprintf('Gaussian bandpass: fc=%.0f kHz, R=%.1f kHz', fc/1e3, R/1e3));
            grid on;

            testCase.verifyGreaterThan(psd_in - psd_out, 17, ...
                sprintf('Bandpass rejection %.1f dB, expected > 17 dB', ...
                psd_in - psd_out));
        end

        function testOption2_gaussianity(testCase)
            % alpha=2 should produce Gaussian output (kurtosis ~ 3)
            noise = make_noise_struct(2);
            input_size = [testCase.N, 1];
            w = noisegen(input_size, testCase.fs, 1, noise);

            k = kurtosis(w);

            figure('Name', 'Option2_gaussianity');
            histogram(w, 200, 'Normalization', 'pdf'); hold on;
            x = linspace(min(w), max(w), 500);
            plot(x, normpdf(x, 0, std(w)), 'r', 'LineWidth', 1.5);
            xlabel('Amplitude'); ylabel('PDF');
            title(sprintf('Gaussianity check (kurtosis = %.2f)', k));

            testCase.verifyEqual(k, 3, 'RelTol', 0.15, ...
                sprintf('Kurtosis %.2f, expected ~3 for Gaussian', k));
        end

        %% ============================================================
        %  Option 3: Impulsive (alpha-stable) noise (alpha < 2)
        % =============================================================

        function testOption3_size_and_finite(testCase)
            noise = make_noise_struct(1.7);
            M = size(noise.beta, 1);
            input_size = [testCase.N_SHORT, M];
            w = noisegen(input_size, testCase.fs, 1:M, noise);
            testCase.verifySize(w, input_size);
            testCase.verifyTrue(all(isfinite(w), 'all'));
        end

        function testOption3_various_alpha(testCase)
            % Test a range of stability indices
            alphas = [1.2, 1.5, 1.7, 1.9];
            input_size = [100000, 2];
            for k = 1:length(alphas)
                noise = make_noise_struct(alphas(k));
                w = noisegen(input_size, testCase.fs, [1, 2], noise);
                testCase.verifySize(w, input_size);
                testCase.verifyTrue(all(isfinite(w), 'all'), ...
                    sprintf('Non-finite values for alpha = %.1f', alphas(k)));
            end
        end

        function testOption3_heavier_tail(testCase)
            % Lower alpha should produce heavier tails (higher kurtosis)
            input_size = [500000, 1];
            noise_heavy = make_noise_struct(1.2);
            noise_light = make_noise_struct(1.9);

            rng(1994);
            w_heavy = noisegen(input_size, testCase.fs, 1, noise_heavy);
            rng(1994);
            w_light = noisegen(input_size, testCase.fs, 1, noise_light);

            % Plot
            figure('Name', 'Option3_tails');
            edges = linspace(-10, 10, 200);
            histogram(w_light, edges, 'Normalization', 'pdf', ...
                'DisplayName', '\alpha=1.9'); hold on;
            histogram(w_heavy, edges, 'Normalization', 'pdf', ...
                'DisplayName', '\alpha=1.2');
            xlabel('Amplitude'); ylabel('PDF');
            title('Tail comparison'); legend;
            set(gca, 'YScale', 'log');

            k_heavy = kurtosis(w_heavy);
            k_light = kurtosis(w_light);
            testCase.verifyGreaterThan(k_heavy, k_light, ...
                sprintf('alpha=1.2 kurtosis (%.1f) should exceed alpha=1.9 (%.1f)', ...
                k_heavy, k_light));
        end

        function testOption3_rms_scaling(testCase)
            % For impulsive (alpha < 2) noise the variance is undefined, so power
            % is quantified by the alpha-stable pseudo-power 2*c^2, where c is the
            % scale parameter; it reduces to the variance when alpha = 2 [Chitre
            % 2007].  beta is normalized so the pseudo-powers summed over channels
            % equal the channel count.
            alpha = 1.9;
            noise = make_noise_struct(alpha);
            M = size(noise.beta, 1);
            input_size = [testCase.N, M];
            w = noisegen(input_size, testCase.fs, 1:M, noise);

            total_pp = 0;
            for m = 1:M
                total_pp = total_pp + pseudo_power(w(:, m), alpha);
            end

            testCase.verifyEqual(total_pp, M, 'RelTol', 0.15, ...
                sprintf('sum(pseudo-power) = %.2f, expected ~%d', total_pp, M));
        end

        function testOption3_resampling(testCase)
            % Correct output when noise.Fs != fs
            noise = make_noise_struct(1.7);
            input_size = [100000, 2];
            w = noisegen(input_size, testCase.fs, [1, 2], noise);
            testCase.verifySize(w, input_size);
            testCase.verifyTrue(all(isfinite(w), 'all'));
        end

        function testOption3_bandpass(testCase)
            % Verify bandpass filtering for impulsive noise
            noise = make_noise_struct(1.7);
            fc = noise.fc;
            R = noise.R;

            input_size = [testCase.N_SHORT, 2];
            w = noisegen(input_size, testCase.fs, [1, 2], noise);

            [pxx, f] = pwelch(w(:, 1), hann(8192), 4096, 8192, testCase.fs);
            pxx_dB = 10*log10(pxx);

            in_band = (f >= fc - R/2) & (f <= fc + R/2);
            out_low = (f >= 100) & (f <= fc - R);
            out_high = (f >= fc + R) & (f <= testCase.fs/2 - 100);

            psd_in = mean(pxx_dB(in_band));
            psd_out = mean(pxx_dB(out_low | out_high));

            % Plot
            figure('Name', 'Option3_bandpass');
            plot(f/1e3, pxx_dB); hold on;
            xline((fc - R/2)/1e3, 'r--'); xline((fc + R/2)/1e3, 'r--');
            xlabel('Frequency [kHz]'); ylabel('PSD [dB]');
            title(sprintf('Impulsive bandpass: fc=%.0f kHz, R=%.1f kHz', ...
                fc/1e3, R/1e3));
            grid on;

            testCase.verifyGreaterThan(psd_in - psd_out, 17, ...
                sprintf('Bandpass rejection %.1f dB, expected > 17 dB', ...
                psd_in - psd_out));
        end

        function testOption3_alpha2_matches_gaussian(testCase)
            % alpha = 2 should look Gaussian-like (kurtosis ~ 3),
            % while alpha = 1.5 should have heavier tails
            input_size = [500000, 1];

            rng(42);
            noise_g = make_noise_struct(2);
            w_g = noisegen(input_size, testCase.fs, 1, noise_g);

            rng(42);
            noise_i = make_noise_struct(1.5);
            w_i = noisegen(input_size, testCase.fs, 1, noise_i);

            k_g = kurtosis(w_g);
            k_i = kurtosis(w_i);

            testCase.verifyGreaterThan(k_i, k_g, ...
                sprintf('alpha=1.5 kurtosis (%.1f) should exceed alpha=2 (%.1f)', ...
                k_i, k_g));
        end

        function testOption3_spatial_correlation(testCase)
            % For alpha < 2, Pearson correlation overestimates dependence
            % because heavy-tailed outliers inflate the sample covariance.
            % Spearman (rank) correlation is robust to this and tracks the
            % Gaussian-predicted structure more closely.
            %
            % With zero perturbation, all beta profiles are proportional
            % to the same base FIR, so the bandpass does not alter the
            % correlation structure.
            noise = make_noise_struct(1.7, 0);
            M = size(noise.beta, 1);
            K = size(noise.beta, 3);
            input_size = [testCase.N, M];
            w = noisegen(input_size, testCase.fs, 1:M, noise);

            C_pearson = corrcoef(w);
            % Spearman = Pearson on ranks (no Statistics Toolbox needed)
            w_ranked = zeros(size(w));
            for m = 1:size(w, 2)
                [~, idx] = sort(w(:, m));
                w_ranked(idx, m) = (1:size(w, 1)).';
            end
            C_spearman = corrcoef(w_ranked);

            % Gaussian-predicted correlation (reference)
            R_theory = zeros(M);
            for k = 1:K
                Bk = noise.beta(:, :, k);
                R_theory = R_theory + Bk * Bk.';
            end
            d = sqrt(diag(R_theory));
            C_theory = R_theory ./ (d * d.');

            % Plot
            figure('Name', 'Option3_correlation');

            subplot(221);
            imagesc(C_theory); colorbar; axis square;
            title('Gaussian-predicted C'); xlabel('Channel'); ylabel('Channel');

            subplot(222);
            imagesc(C_pearson); colorbar; axis square;
            title(sprintf('Pearson C (\\alpha=%.1f)', noise.alpha));
            xlabel('Channel'); ylabel('Channel');

            subplot(223);
            imagesc(C_spearman); colorbar; axis square;
            title(sprintf('Spearman C (\\alpha=%.1f)', noise.alpha));
            xlabel('Channel'); ylabel('Channel');

            subplot(224);
            offsets = 1:M-1;
            c_theory_d = arrayfun(@(d) mean(diag(C_theory, d)), offsets);
            c_pearson_d = arrayfun(@(d) mean(diag(C_pearson, d)), offsets);
            c_spearman_d = arrayfun(@(d) mean(diag(C_spearman, d)), offsets);
            plot(offsets, c_theory_d, 'ko-', 'DisplayName', 'Gaussian theory'); hold on;
            plot(offsets, c_pearson_d, 'rs-', 'DisplayName', 'Pearson');
            plot(offsets, c_spearman_d, 'b^-', 'DisplayName', 'Spearman');
            xlabel('Element separation |i-j|'); ylabel('Mean correlation');
            title('Correlation decay'); legend; grid on;

            sgtitle(sprintf('Impulsive (\\alpha=%.1f) spatial correlation', noise.alpha));

            % Structural checks (Spearman is the robust metric)
            testCase.verifyGreaterThan(abs(C_spearman(1,2)), abs(C_spearman(1, M)), ...
                'Adjacent channels should be more correlated than distant ones');

            c_vs_d = arrayfun(@(d) mean(abs(diag(C_spearman, d))), 1:M-1);
            testCase.verifyTrue(c_vs_d(1) > c_vs_d(end), ...
                'Correlation should decay with element separation');
        end

        %% ============================================================
        %  Mixing structure: exact checks with small hand-built beta
        % =============================================================
        %
        % The tests above use make_noise_struct, whose beta is nearly
        % symmetric in (i, j) and is compared through normalized
        % correlation.  Those tests cannot see a transposed beta, a
        % reversed time direction, a wrong array_index mapping, or the
        % scale of the alpha-stable drivers.  Each test below is built so
        % that one of these errors moves the result outside its tolerance.

        function testMixing_covariance_is_not_transposed(testCase)
            % Zero-lag covariance equals sum_k B_k B_k^T, not sum_k B_k^T B_k.
            % The raw covariance is compared, not the correlation coefficient,
            % so the scale of beta is checked too.
            beta = make_beta(3, 4);
            w = mix(200000, beta, 1:3, testCase.fs, testCase.fs, 2, 11);
            C = cov(w);
            R0 = zeros(3);
            R0_transposed = zeros(3);
            for k = 1:4
                R0 = R0 + beta(:, :, k) * beta(:, :, k).';
                R0_transposed = R0_transposed + beta(:, :, k).' * beta(:, :, k);
            end

            err = norm(C - R0, 'fro') / norm(R0, 'fro');
            err_transposed = norm(C - R0_transposed, 'fro') / norm(R0, 'fro');
            testCase.verifyLessThan(err, 0.05, ...
                sprintf('Covariance mismatch: relative error %.4f', err));
            testCase.verifyGreaterThan(err_transposed, 0.5, ...
                'Test beta cannot distinguish a transpose');
        end

        function testMixing_runs_forward_in_time(testCase)
            % Lag-1 cross-covariance pins the direction of time.
            %
            % The generator mixes forward, w_i(n) = sum_{j,k} beta_ij(k) eta_j(n + k),
            % the convention under which NoiseModels.jl estimates beta.  Then
            % E[w(n) w(n+1)^T] = sum_k B_{k+1} B_k^T.  Mixing backward,
            % eta_j(n - k), gives the transpose.  The zero-lag covariance is the
            % same either way.
            beta = make_beta(3, 4);
            w = mix(200000, beta, 1:3, testCase.fs, testCase.fs, 2, 11);
            R1 = w(1:end-1, :).' * w(2:end, :) / (size(w, 1) - 1);
            forward = zeros(3);
            for k = 1:3
                forward = forward + beta(:, :, k+1) * beta(:, :, k).';
            end
            backward = forward.';

            err = norm(R1 - forward, 'fro') / norm(forward, 'fro');
            err_backward = norm(R1 - backward, 'fro') / norm(forward, 'fro');
            testCase.verifyLessThan(err, 0.05, ...
                sprintf('Lag-1 covariance mismatch: relative error %.4f', err));
            testCase.verifyGreaterThan(err_backward, 0.5, ...
                'Test beta cannot distinguish the time direction');
        end

        function testMixing_subset_equals_slice(testCase)
            % With the same seed, a subset of array_index is the matching
            % columns of the full draw, in the order requested.
            beta = make_beta(4, 3);
            w_all = mix(500, beta, 1:4, testCase.fs, testCase.fs, 2, 3);
            w_sub = mix(500, beta, [3, 1], testCase.fs, testCase.fs, 2, 3);
            testCase.verifyEqual(w_sub, w_all(:, [3, 1]), 'AbsTol', 1e-12);
        end

        function testMixing_array_index_selects_element(testCase)
            % Elements with powers 1, 1e2 and 1e4 show which one array_index
            % picked.
            beta = zeros(3, 3, 1);
            for i = 1:3
                beta(i, i, 1) = 10^(i-1);
            end
            w = mix(50000, beta, [3, 1], testCase.fs, testCase.fs, 2, 5);
            p = mean(w.^2, 1);
            testCase.verifyTrue(p(1) > 0.5e4 && p(1) < 2e4, ...
                sprintf('array_index 3 gave power %.3g, expected 1e4', p(1)));
            testCase.verifyTrue(p(2) > 0.5 && p(2) < 2, ...
                sprintf('array_index 1 gave power %.3g, expected 1', p(2)));
        end

        function testMixing_sas_characteristic_function(testCase)
            % Identity mixing gives SaS noise with scale 1/sqrt(2), whose
            % characteristic function is exp(-|t / sqrt(2)|^alpha).
            %
            % Unlike kurtosis, which is infinite for alpha < 2, the empirical
            % characteristic function is bounded; its standard error here is
            % < 0.003.
            beta = reshape(eye(2), 2, 2, 1);
            for alpha = [1.2, 1.5, 1.9]
                w = mix(100000, beta, 1:2, testCase.fs, testCase.fs, alpha, 9);
                for t = [0.5, 1, 2]
                    phi = mean(cos(t * w), 'all');
                    expected = exp(-abs(t / sqrt(2))^alpha);
                    testCase.verifyEqual(phi, expected, 'AbsTol', 0.01, ...
                        sprintf('alpha=%.1f, t=%.1f: E[cos(tw)] = %.4f, expected %.4f', ...
                        alpha, t, phi, expected));
                end
            end
        end

        function testMixing_resampling_changes_content(testCase)
            % Resampling changes the lag-1 autocorrelation, not only the length.
            %
            % Measured at Fs = 48 kHz the lag-1 autocorrelation is 0.47;
            % upsampling to 96 kHz raises it to 0.83 and downsampling to 24 kHz
            % lowers it to 0.27.
            beta = make_beta(2, 3);
            r1 = @(x) sum(x(1:end-1) .* x(2:end)) / sum(x.^2);

            fs_out = [24000, 48000, 96000];
            r = zeros(size(fs_out));
            for n = 1:length(fs_out)
                w = mix(100000, beta, 1:2, fs_out(n), testCase.fs, 2, 5);
                testCase.verifySize(w, [100000, 2]);
                testCase.verifyTrue(all(isfinite(w), 'all'));
                r(n) = r1(w(:, 1));
            end
            testCase.verifyTrue(r(2) > 0.4 && r(2) < 0.55, ...
                sprintf('lag-1 at the measured rate: %.3f', r(2)));
            testCase.verifyGreaterThan(r(3), 0.7, ...
                sprintf('lag-1 at 96 kHz: %.3f', r(3)));
            testCase.verifyLessThan(r(1), 0.35, ...
                sprintf('lag-1 at 24 kHz: %.3f', r(1)));
        end

    end
end


%% ====================================================================
%  Helper functions
% =====================================================================

function noise = make_noise_struct(alpha, perturb)
% Construct a synthetic noise struct that mimics real experimental
% data from a 12-element ULA.
%
% The beta mixing matrix is built as follows:
%   1. Design a bandpass FIR (K=65 taps) at the channel center
%      frequency.  This captures the spectral shaping observed
%      in real measured mixing coefficients.
%   2. Scale each (i,j) pair by 0.5^|i-j| to model the spatial
%      correlation decay of a linear array.
%   3. Add random perturbations scaled by PERTURB (default 0.05),
%      as observed in real data.
%
% Parameters are modeled on a 12-element array with:
%   Fs = 39062.5 Hz, fc = 13 kHz, R ~ 4.9 kHz.

if nargin < 2
    perturb = 0.05;
end

M = 12;           % Number of array elements
K = 65;           % Number of mixing taps
Fs = 39062.5;     % Noise sampling rate [Hz]
fc = 13000;       % Center frequency [Hz]
R = 4882.8125;    % Bandwidth [Hz]

% --- Bandpass FIR as base tap profile ---
% Normalized cutoff frequencies for fir1
f_lo = (fc - R/2) / (Fs/2);
f_hi = (fc + R/2) / (Fs/2);
base_profile = fir1(K-1, [f_lo, f_hi]);
base_profile = base_profile(:);

% --- Build beta with spatial decay ---
rng_state = rng;
rng(2024);  % Deterministic for reproducibility

decay_rate = 0.5;

beta = zeros(M, M, K);
for i = 1:M
    for j = 1:M
        d = abs(i - j);
        scale = decay_rate^d;
        perturbation = perturb * scale * randn(K, 1);
        beta(i, j, :) = scale * base_profile + perturbation;
    end
end

rng(rng_state);  % Restore RNG state

% --- Normalize the pseudo-powers to sum to M ---
% Power is quantified by the alpha-stable pseudo-power 2*c^2, where c is
% the scale parameter; it reduces to the variance when alpha = 2.  With
% drivers of scale 1/sqrt(2), channel i is SaS with pseudo-power
% (sum_{j,k} |beta(i,j,k)|^alpha)^(2/alpha), so scaling each channel's
% taps to unit alpha-norm gives it unit pseudo-power, and a further
% sqrt(g(i)) gives it pseudo-power g(i).  g varies mildly across the
% elements (ratio max/min ~ 1.5) and sums to M, as in the released files.
% For alpha = 2 this is the L2 (energy) norm.
g = 1 + 0.2 * linspace(-1, 1, M).';
for i = 1:M
    beta(i, :, :) = sqrt(g(i)) * beta(i, :, :) / sum(abs(beta(i, :, :)).^alpha, 'all')^(1/alpha);
end

noise = struct();
noise.Fs = Fs;
noise.R = R;
noise.alpha = alpha;
noise.beta = beta;
noise.fc = fc;
noise.version = 1.0;
end


function beta = make_beta(M, K)
% Mixing coefficients that are asymmetric in (i, j) and vary with lag k,
% so that beta and its transpose (in i, j or in k) give different
% statistics.
[i, j, k] = ndgrid(1:M, 1:M, 1:K);
beta = cos(1.3*i + 0.7*j + 0.5*k) ./ k;
end

function w = mix(n, beta, array_index, fs, Fs, alpha, seed)
% Seed the RNG and draw N samples of mixing noise from a minimal noise
% struct around BETA.
noise = struct('Fs', Fs, 'alpha', alpha, 'beta', beta, 'version', 1.0);
rng(seed);
w = noisegen([n, length(array_index)], fs, array_index, noise);
end

function k = kurtosis(x)
x = x(:);
mu = mean(x);
m2 = mean((x - mu).^2);
m4 = mean((x - mu).^4);
k = m4 / m2^2;
end

function y = normpdf(x, mu, sigma)
y = 1 / (sigma * sqrt(2*pi)) * exp(-0.5 * ((x - mu) / sigma).^2);
end

function pp = pseudo_power(x, alpha)
% Estimate the symmetric alpha-stable pseudo-power 2*c^2 of samples X,
% where c is the scale parameter (cf = exp(-(c|t|)^alpha)).  Uses the
% fractional lower-order moment E|X|^p = C(p,alpha) * c^p for 0 < p < alpha
% (Samorodnitsky & Taqqu, 1994):
%   C(p,alpha) = 2^p * gamma((p+1)/2) * gamma(1 - p/alpha)
%                / (sqrt(pi) * gamma(1 - p/2)).
% For alpha = 2 this returns the variance.
x = x(:);
p = 1;   % must satisfy p < alpha
C = 2^p * gamma((p+1)/2) * gamma(1 - p/alpha) / (sqrt(pi) * gamma(1 - p/2));
c = (mean(abs(x).^p) / C)^(1/p);
pp = 2 * c^2;
end
