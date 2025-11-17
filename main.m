function main(mat_file_path)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Spectrogram generation from WiFi raw data
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % clear variables; % REMOVED to allow argument passing
    close all

    ts = 1/100; % sampling rate
    time_window = 0.3;
    sample_shift = 8; % shift between time windows
    freq = 1:1:70; % frequencies in the spectrogram
    nPCA = 5; % number of PCA components
    fft_mtx = exp(-1j*2*pi*freq'*ts*(0:floor(time_window/ts)-1));
    
    % --- LOAD DYNAMICALLY ---
    fprintf('Loading data from: %s\n', mat_file_path);
    wifi_csi = load(mat_file_path);
    
    % wifi_csi = wifi_csi.csi_total; % (Commented out as per your original script)
    wifi_csi = wifi_csi.csi_matrix_output;
    wifi_csi = abs(wifi_csi);

    % Butterworth LPF 
    f_cut = 45;
    fs = 1/ts;
    [b,a] = butter(10,f_cut/(fs/2));
    rec_sig_butter = filter(b,a,wifi_csi);
    
    % Note: Assuming 'remove_low_freq' is in the path or helper functions
    rec_sig_butter = remove_low_freq(rec_sig_butter, floor(.3/ts));

    % PCA denoising
    % Note: Assuming 'PCA_filter' is in the path
    rec_sig_PCA = PCA_filter(rec_sig_butter, ts, 1:nPCA);

    % Generate the spectrogram of each PCA component
    % Note: Assuming 'time_freq_analysis' and 'remove_noise_floor' are in path
    for p = 1:nPCA
        S = time_freq_analysis(rec_sig_PCA(:,p), time_window, ts, fft_mtx, sample_shift);
        time = sample_shift*ts*(0:size(S,2)-1);
        S = remove_noise_floor(S, freq);
        spectrogram_data(:,:,p) = abs(S); % Renamed variable to avoid conflict with function 'spectrogram'                   
    end

    % Add the spectrograms of all PCA components
    spectrogram_sum = sum(abs(spectrogram_data),3);

    % Normalize such that sum of each column is 1
    spectrogram_sum = spectrogram_sum ./sum(spectrogram_sum,1);

    % Gaussian filter 
    spectrogram_final = imgaussfilt(spectrogram_sum,2,'FilterSize',5);

    % Plot
    figure(1);
    hold on;
    surf(time, freq, spectrogram_final,'LineStyle','none');
    colormap(jet);
    axis([time(1), time(end), freq(1), freq(end)]);
    view(2)
    xlabel("Time (seconds)");
    ylabel("Frequency (Hz)");
    title(['Spectrogram for ', mat_file_path], 'Interpreter', 'none');
end