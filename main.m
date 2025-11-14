%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Spectrogram generation from WiFi raw data
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear variables
close all

ts = 1/100; % sampling rate
time_window = 0.3;
sample_shift = 8; % shift between time windows
freq = 1:1:70; % frequencies in the spectrogram
nPCA = 5; % number of PCA components
fft_mtx = exp(-1j*2*pi*freq'*ts*(0:floor(time_window/ts)-1));
wifi_csi = load("/home/mingzhe/data_collection/mat_file/11_14_ep_1.mat");
%wifi_csi = load("../Dataset/Arthritis__QVJXZZ__2__1.mat");
% wifi_csi = load("/home/mingzhe/linux-80211n-csitool-supplementary/matlab/sample_data/test.dat");
%in the original file it is wifi_csi.csi_total
%wifi_csi = wifi_csi.csi_total;
wifi_csi = wifi_csi.csi_matrix_output;
wifi_csi = abs(wifi_csi);

% Butterworth LPF 
f_cut = 45;
fs = 1/ts;
[b,a] = butter(10,f_cut/(fs/2));
rec_sig_butter = filter(b,a,wifi_csi);
rec_sig_butter = remove_low_freq(rec_sig_butter, floor(.3/ts));

% PCA denoising
rec_sig_PCA = PCA_filter(rec_sig_butter, ts, 1:nPCA);

% Generate the spectrogram of each PCA component
for p = 1:nPCA
    S = time_freq_analysis(rec_sig_PCA(:,p), time_window, ts, fft_mtx, sample_shift);
    time = sample_shift*ts*(0:size(S,2)-1);
    S = remove_noise_floor(S, freq);
    spectrogram(:,:,p) = abs(S);                    
end

% Add the spectrograms of all PCA components
spectrogram = sum(abs(spectrogram),3);

% Normalize such that sum of each column is 1
spectrogram = spectrogram ./sum(spectrogram,1);

% Gaussian filter (As in Wang, W., Liu, A.X. and Shahzad, M., 2016,
% September. Gait recognition using wifi signals. In Proceedings of the
% 2016 ACM international joint conference on pervasive and ubiquitous
% computing (pp. 363-373).)
spectrogram = imgaussfilt(spectrogram,2,'FilterSize',5);

% Plot
figure(1);
hold on;
surf(time, freq, spectrogram,'LineStyle','none');
colormap(jet);
axis([time(1), time(end), freq(1), freq(end)]);
view(2)
xlabel("Time (seconds)");
ylabel("Frequency (Hz)");