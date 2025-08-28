% step 7: 
clear; clc;

%  load ground truth 
load('gt_clean.mat','gt','px_um','fov_x_um');
fov_y_um = fov_x_um;
[ny,nx] = size(gt);

% add noise
rng(42);
gt_noisy = gt + 0.05*randn(size(gt));
gt_noisy = min(max(gt_noisy,0),1);

% low-pass filtering 
na = 0.5;
lambda = 0.65;
f_c = 2*na/lambda;

% fft and OTF
GT_fft = fftshift(fft2(gt_noisy));
fx = (-nx/2:nx/2-1)/fov_x_um;
fy = (-ny/2:ny/2-1)/fov_y_um;
[FX, FY] = meshgrid(fx, fy);
R = sqrt(FX.^2 + FY.^2);
otf = double(R <= f_c);

IMG_FT = GT_fft .* otf;
img_blurred = real(ifft2(ifftshift(IMG_FT)));
img_blurred = (img_blurred - min(img_blurred(:))) / (max(img_blurred(:)) - min(img_blurred(:)));

% structured illumination
freq_sim = 1.5;
thetas = [0, pi/3, 2*pi/3];  
n_orient = length(thetas);
n_phases = 10;
phases = 2*pi*(0:n_phases-1)/n_phases;

x = ((0:nx-1)-nx/2)*px_um;
y = ((0:ny-1)-ny/2)*px_um;
[X,Y] = meshgrid(x,y);

img_mod_all = zeros(ny,nx,n_orient,n_phases);

for i = 1:n_orient
    theta = thetas(i);
    kx = freq_sim*cos(theta);
    ky = freq_sim*sin(theta);
    for p = 1:n_phases
        phase = phases(p);
        illum = 0.5*(1 + cos(2*pi*(kx*X + ky*Y) + phase));
        img_mod = img_blurred .* illum;
        % normalize
        p1 = prctile(img_mod(:),1); p99 = prctile(img_mod(:),99);
        img_mod = (img_mod - p1)/(p99 - p1 + eps);
        img_mod = min(max(img_mod,0),1);
        img_mod_all(:,:,i,p) = img_mod;
    end
end

% frequency separation and reconstruction 
F_recon_total = zeros(ny,nx);
sigma_mask = 0.15*f_c;
eps_val = 1e-6;

% Define the full SIM OTF for weighting
f_sim_cutoff = f_c + freq_sim;
otf_sim = double(R <= f_sim_cutoff);

for i = 1:n_orient
    theta = thetas(i);
    kx = freq_sim*cos(theta);
    ky = freq_sim*sin(theta);
    for p = 1:n_phases
        img_mod = img_mod_all(:,:,i,p);
        F = fftshift(fft2(img_mod));
        
        % Corrected variable name: using R instead of R_curr
        center_mask = exp(-(R/(f_c*0.8)).^2);
        pos_mask    = exp(-(((FX - kx).^2 + (FY - ky).^2)/(sigma_mask*0.7)^2));
        neg_mask    = exp(-(((FX + kx).^2 + (FY + ky).^2)/(sigma_mask*0.7)^2));
        
        F_recon_total = F_recon_total + ...
                        (F .* center_mask) + ...
                        (F .* pos_mask .* exp(-1i * phase)) + ...
                        (F .* neg_mask .* exp(1i * phase));
    end
end

F_recon_total = F_recon_total .* otf_sim; 

% inverse FFT and contrast normalization
img_recon = real(ifft2(ifftshift(F_recon_total)));

p_low = prctile(img_recon(:), 0.5);
p_high = prctile(img_recon(:), 99.5);

img_recon = (img_recon - p_low) / (p_high - p_low + eps);
img_recon = min(max(img_recon,0),1);

% final display 
figure('Position',[100 100 1400 500]);

subplot(1,3,1);
imagesc(x,y,gt_noisy); colormap gray; axis image off; set(gca,'YDir','normal');
title('Noisy GT');

subplot(1,3,2);
imagesc(x,y,img_blurred); colormap gray; axis image off; set(gca,'YDir','normal');
title('Diffraction-limited blurred');

subplot(1,3,3);
imagesc(x,y,img_recon); colormap gray; axis image off; set(gca,'YDir','normal');
title('Improved SIM Reconstruction');
