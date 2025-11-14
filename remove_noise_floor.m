function spectrogram2 = remove_noise_floor(spectrogram, freq)

S = spectrogram(freq>=70, :);
NF = mean(S(:)) ;

spectrogram2 = spectrogram - NF;
spectrogram2(spectrogram <= 0) = 0;
