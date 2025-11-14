function S = time_freq_analysis(X, time_window, ts, fft_mtx, sample_shift)
% Main function that computes the spectrogram based on the method suggested
% in B. Korany, C. R. Karanam, H. Cai, and Y. Mostofi, titled
% "XModal-ID: Using WiFi for Through-Wall Person Identification from
% Candidate Video Footage," 25th Annual International Conference on
% Mobile Computing and Networking (MobiCom), October 2019.

rec_sig_buff = buffer(X, floor(time_window/ts), floor(time_window/ts)-sample_shift, 'nodelay' ); 
K = 3;
t = 20*ts*[-floor(time_window/2/ts):floor(time_window/2/ts)-1]';
Psi(:,1) = (1/nthroot(pi,4))*exp(-t.^2/2);
Psi(:,2) = sqrt(2).*t.*Psi(:,1);
for k = 3 : K
    Psi(:,k) = t.* sqrt(2/(k-1)).*Psi(:,k-1) - sqrt((k-2)/(k-1)).*Psi(:,k-2);
end
Psi = flipud(Psi);
for k = 1: K
    STFT_cmplx(:,:,k) = fft_mtx*(repmat(Psi(:,k),1,size(rec_sig_buff,2)).*exp(-1j*2*pi*ones(size(rec_sig_buff,1),1)*ts*[0:size(rec_sig_buff,2)-1]).*rec_sig_buff);
    Pk = sum(abs(rec_sig_buff).^2 .* repmat(Psi(:,k).^2,1,size(rec_sig_buff,2)));
    for n = 0 : K-1 
       MM =  sum(abs(rec_sig_buff).^2 .* repmat(Psi(:,k).^2 .* (t/20).^n,1,size(rec_sig_buff,2)))./ Pk;
       M(n+1,k,:) = permute(MM,[1 3 2]);
    end
end
for tt = 1 : size(M,3)
    d(:,tt) = M(:,:,tt)\[1;zeros(K-1,1)];
end
S = sum(repmat(permute(d, [3 2 1]),[size(STFT_cmplx,1) 1 1]).* abs(STFT_cmplx).^2,3);
S = abs(S);
S = S./sum(S,1);
S2 = abs(fft_mtx*rec_sig_buff);
S = 1*S + 2*S2./sum(S2,1);
S = S./sum(S,1);  
end
