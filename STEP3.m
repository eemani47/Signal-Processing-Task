% step 3:
load('gt_blurred.mat','img','px_um','fov_x_um','fov_y_um');

% parameters of sinusoidal illumination
freq_sim = 1.5;                          % cycles/µm
thetas = [0, pi/3, 2*pi/3];              % orientations
n_phases = 3;                            
phases = 2*pi*(0:n_phases-1)/n_phases;   

% grid
[ny,nx] = size(img);
x = ((0:nx-1) - nx/2) * px_um;
y = ((0:ny-1) - ny/2) * px_um;
[X, Y] = meshgrid(x, y);

% store all modulated images
img_mod_all = zeros(ny,nx,length(thetas),n_phases);

for i = 1:length(thetas)
    theta = thetas(i);
    kxi = freq_sim * cos(theta);
    kyi = freq_sim * sin(theta);
    for p = 1:n_phases
        phase = phases(p);
        illum = 0.5 * (1 + cos(2*pi*(kxi*X + kyi*Y) + phase));
        img_mod = img .* illum;
        % normalize
        p1 = prctile(img_mod(:),1); p99 = prctile(img_mod(:),99);
        img_mod = (img_mod - p1)/(p99 - p1 + eps);
        img_mod = min(max(img_mod,0),1);
        img_mod_all(:,:,i,p) = img_mod;
    end
end

save('gt_modulated_all.mat','img_mod_all','px_um','fov_x_um','fov_y_um','freq_sim','thetas','phases');


figure;
imagesc(x,y,img_mod_all(:,:,1,1)); colormap gray; axis image; set(gca,'YDir','normal');
title('Example structured illumination image');


