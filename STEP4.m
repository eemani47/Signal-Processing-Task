% step 4: 
load('gt_clean.mat','gt');
load('gt_modulated_all.mat','img_mod_all','thetas');

GT_fft = fftshift(fft2(gt));
GT_fft_mag = log(1 + abs(GT_fft));

figure('Position',[100 100 1600 500]);
subplot(1,length(thetas)+1,1);
imagesc(GT_fft_mag); colormap gray; axis image off;
title('Fourier spectrum of GT');

for i = 1:length(thetas)
    img_mean = mean(img_mod_all(:,:,i,:),4);   % average over phases
    MOD_fft = fftshift(fft2(img_mean));
    MOD_fft_mag = log(1 + abs(MOD_fft));
    subplot(1,length(thetas)+1,i+1);
    imagesc(MOD_fft_mag); colormap gray; axis image off;
    title(['Modulated, \theta = ' num2str(round(thetas(i)*180/pi)) '°']);
end

