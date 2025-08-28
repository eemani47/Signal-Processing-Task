%  step 5: 

% load modulated images
load('gt_modulated_all.mat','img_mod_all','px_um','fov_x_um','thetas','phases');

% pick first orientation and first phase for visualization
img_mod = img_mod_all(:,:,1,1);

% fix fov_y_um if missing
if ~exist('fov_y_um','var'); fov_y_um = fov_x_um; end

% microscope + illumination params
na = 0.5;           
lambda = 0.65;      
freq_sim = 1.5;     
theta = 0;          

% FFT of modulated image
F = fftshift(fft2(img_mod));

% frequency grid in cycles/µm
[ny,nx] = size(img_mod);
fx = (-nx/2:nx/2-1) / fov_x_um;
fy = (-ny/2:ny/2-1) / fov_y_um;
[FX,FY] = meshgrid(fx,fy);
R = sqrt(FX.^2 + FY.^2);

% cutoff radius
f_c = 2*na/lambda;      

% illumination wavevector
kx = freq_sim*cos(theta);
ky = freq_sim*sin(theta);

% ----- masks -----
center_mask = exp(-((R./f_c).^2));
pos_mask    = exp(-(((FX - kx).^2 + (FY - ky).^2)/f_c^2).^4); % sharper for visualization
neg_mask    = exp(-(((FX + kx).^2 + (FY + ky).^2)/f_c^2).^4);

% apply masks
F_center = F .* center_mask;
F_pos    = F .* pos_mask;
F_neg    = F .* neg_mask;

% back to spatial domain
img_center = real(ifft2(ifftshift(F_center)));
img_high   = real(ifft2(ifftshift(F_pos + F_neg)));

% normalize results
norm_img = @(im) min(max((im - prctile(im(:),1)) / ...
                        (prctile(im(:),99)-prctile(im(:),1)+eps),0),1);
img_center = norm_img(img_center);
img_high   = norm_img(img_high);

% spatial coords
x = ((0:nx-1) - nx/2) * px_um;
y = ((0:ny-1) - ny/2) * px_um;

% ---------------- final figure ----------------
figure('Position',[100 100 1200 800]);

% FFT with masks
subplot(2,3,1);
imagesc(fx,fy,log(1+abs(F))); colormap gray; axis image off;
title('FFT of Modulated Image');
hold on;
contour(fx,fy,center_mask,[0.5 0.5],'r','LineWidth',1.5); 
contour(fx,fy,pos_mask,[0.5 0.5],'g','LineWidth',1.5); 
contour(fx,fy,neg_mask,[0.5 0.5],'b','LineWidth',1.5);
plot([0 0],[fy(1) fy(end)],'w--','LineWidth',1);
plot([fx(1) fx(end)],[0 0],'w--','LineWidth',1);
hold off;

% Center mask
subplot(2,3,2);
imagesc(fx,fy,center_mask); axis image off; 
title('Center mask');
hold on; plot([0 0],[fy(1) fy(end)],'w--','LineWidth',1); plot([fx(1) fx(end)],[0 0],'w--','LineWidth',1); hold off;

% +k mask
subplot(2,3,3);
imagesc(fx,fy,pos_mask); axis image off; 
title('+k mask');
hold on; plot([0 0],[fy(1) fy(end)],'w--','LineWidth',1); plot([fx(1) fx(end)],[0 0],'w--','LineWidth',1); hold off;

% -k mask
subplot(2,3,4);
imagesc(fx,fy,neg_mask); axis image off; 
title('-k mask');
hold on; plot([0 0],[fy(1) fy(end)],'w--','LineWidth',1); plot([fx(1) fx(end)],[0 0],'w--','LineWidth',1); hold off;

% low-frequency component
subplot(2,3,5);
imagesc(x,y,img_center); colormap gray; axis image off; set(gca,'YDir','normal');
title('Low-freq component');

% high-frequency component
subplot(2,3,6);
imagesc(x,y,img_high); colormap gray; axis image off; set(gca,'YDir','normal');
title('High-freq component');


