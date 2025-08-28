%  step 2: 
load('gt_clean.mat','gt','px_um','fov_x_um','fov_y_um');

% microscope parameters
na = 0.5;        % numerical aperture
lambda = 0.65;   % wavelength in µm

% spatial size
[nx,ny] = size(gt);                 % rows = y, cols = x

% frequency grid (cycles/µm)
fx = (-nx/2 : nx/2-1) / fov_x_um;   % x-frequency axis
fy = (-ny/2 : ny/2-1) / fov_y_um;   % y-frequency axis
[FX, FY] = meshgrid(fx, fy);
Rho = sqrt(FX.^2 + FY.^2);

% otf (circular low-pass filter)
f_cutoff = 2 * na / lambda;         % cutoff in cycles/µm
otf = double(Rho <= f_cutoff);

% apply otf in frequency domain
GT = fftshift(fft2(gt));
IMG_FT = GT .* otf;
img = abs(ifft2(ifftshift(IMG_FT)));   % diffraction-limited image

% normalize to [0,1]
p1 = prctile(img(:),1);
p99 = prctile(img(:),99);
img = (img - p1) / (p99 - p1 + eps);
img = min(max(img,0),1);

% save outputs
save('gt_blurred.mat','img','px_um','fov_x_um','fov_y_um');
imwrite(im2uint8(img),'gt_blurred.png');

% display
x = ((0:nx-1) - nx/2) * px_um;
y = ((0:ny-1) - ny/2) * px_um;
figure;
imagesc(x,y,img); colormap gray; axis image off; set(gca,'YDir','normal');
hold on;
rectangle('Position',[-fov_x_um/2+1, -fov_y_um/2+1, 5, 0.4], ...
          'FaceColor','w','EdgeColor','none');
text(-fov_x_um/2+3.5, -fov_y_um/2+2, '5 µm', ...
     'Color','w','HorizontalAlignment','center','FontSize',10);
hold off;
title('Diffraction-limited image (Step 2)');


