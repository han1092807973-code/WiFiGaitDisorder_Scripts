function Y = PCA_filter(x, ts, indx)

PCA_filter_width = 1; % in seconds, 1 second as suggested in 
% Wang, W., Liu, A.X., Shahzad, M., Ling, K. and Lu, S., 2015, September.
% Understanding and modeling of wifi signal based human activity recognition.
% In Proceedings of the 21st annual international conference on mobile
% computing and networking (pp. 65-76).
[N_time] = size(x,1);
window_length = ceil(PCA_filter_width/ts);
total_number_windows = floor(N_time/window_length);

Y = [];
for i = 1 : total_number_windows
    H = x((i-1)*window_length+1:i*window_length,:);
    H2 = H;
    [V, ~] = eig(H2'*H2);
    V = fliplr(V);
    Y = [Y ; H2*V(:,indx)];
end