% step 6: 


% load modulated images
load('gt_modulated_all.mat','img_mod_all','px_um','fov_x_um','freq_sim','thetas','phases');
[ny,nx,n_orient,n_phase] = size(img_mod_all);
fov_y_um = fov_x_um;

% spatial & frequency grids
x = ((0:nx-1)-nx/2)*px_um;
y = ((0:ny-1)-ny/2)*px_um;
[FX,FY] = meshgrid((-nx/2:nx/2-1)/fov_x_um, (-ny/2:ny/2-1)/fov_y_um);
R = sqrt(FX.^2 + FY.^2);

% microscope parameters
na = 0.5; 
lambda = 0.65; 
f_c = 2*na/lambda;             % cutoff frequency
sigma_mask = 0.5*f_c;         % soft gaussian width for sidebands
wiener_param = 1e-3;            % stronger regularization for clean reconstruction
eps_val = 1e-12;

% define OTF (circular pupil) and soft mask
OTF = double(R <= f_c);
soft_mask = exp(-(R/f_c).^2);  % suppress ringing

% initialize reconstructed frequency domain
F_recon_total = zeros(ny,nx);

% loop over orientations
for i = 1:n_orient
    theta = thetas(i);
    kx = freq_sim*cos(theta);
    ky = freq_sim*sin(theta);

    % FFT of all phase images
    F_all = zeros(ny,nx,n_phase);
    for p = 1:n_phase
        F_all(:,:,p) = fftshift(fft2(img_mod_all(:,:,i,p)));
    end

    % demodulation in Fourier space
    A = [ones(1,n_phase); exp(1i*phases); exp(-1i*phases)];
    coeffs = pinv(A);
    F0 = sum(F_all .* reshape(coeffs(1,:),1,1,[]), 3);
    Fp = sum(F_all .* reshape(coeffs(2,:),1,1,[]), 3);
    Fn = sum(F_all .* reshape(coeffs(3,:),1,1,[]), 3);

    % shift sidebands
    Fp_shifted = circshift(Fp, [-round(ky*fov_y_um), -round(kx*fov_x_um)]);
    Fn_shifted = circshift(Fn, [ round(ky*fov_y_um),  round(kx*fov_x_um)]);

    % apply soft gaussian masks to reduce ringing
    mask_center = soft_mask;
    mask_pos    = exp(-(((FX - kx).^2 + (FY - ky).^2)/sigma_mask^2));
    mask_neg    = exp(-(((FX + kx).^2 + (FY + ky).^2)/sigma_mask^2));

    F0  = F0 .* mask_center;
    Fp_shifted = Fp_shifted .* mask_pos;
    Fn_shifted = Fn_shifted .* mask_neg;

    % Wiener filtering
    W = conj(OTF) ./ (abs(OTF).^2 + wiener_param);
    F_recon_total = F_recon_total + (F0 + Fp_shifted + Fn_shifted) .* W;
end

% inverse FFT to get final image
img_recon = real(ifft2(ifftshift(F_recon_total)));

% high-contrast normalization
p1 = prctile(img_recon(:),1);
p99 = prctile(img_recon(:),99);
img_recon = (img_recon - p1)/(p99 - p1 + eps_val);
img_recon = min(max(img_recon,0),1);

% display 
figure('Position',[100 100 1200 500]);
load('gt_blurred.mat','img');

subplot(1,2,1);
imagesc(x,y,img); colormap gray; axis image off; set(gca,'YDir','normal');
title('Diffraction-limited image');

subplot(1,2,2);
imagesc(x,y,img_recon); colormap gray; axis image off; set(gca,'YDir','normal');
title('SIM Reconstruction');
