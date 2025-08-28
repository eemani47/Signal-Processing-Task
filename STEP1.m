%  step 1:
rng(42);   % reproducibility

% sampling grid
nx = 512; ny = 512;
px_um = 0.05;                        % pixel size (µm/px)
fov_x_um = nx * px_um;
fov_y_um = ny * px_um;
x = ((0:nx-1) - nx/2) * px_um;
y = ((0:ny-1) - ny/2) * px_um;
[X, Y] = meshgrid(x, y);

% initialize image
gt = zeros(ny, nx);

% gabor patches
n_patches = 18;
for k = 1:n_patches
    x0 = (rand*0.8 - 0.4) * fov_x_um;
    y0 = (rand*0.8 - 0.4) * fov_y_um;
    theta = rand * 2*pi;
    f_cyc = 0.15 + (0.38-0.15) * rand;    
    sigma_um = 0.25 + (0.80-0.25) * rand; 
    contrast = 0.6 + 0.4*rand;
    phase = rand * 2*pi;
    
    g = gabor_patch(X,Y,x0,y0,theta,f_cyc,sigma_um,contrast,phase);
    g = g - mean(g(:));               
    gt = gt + g;
end

% gaussian spots
n_spots = 25;
for k = 1:n_spots
    x0 = (rand*0.9 - 0.45) * fov_x_um;
    y0 = (rand*0.9 - 0.45) * fov_y_um;
    sigma_spot = 0.10 + (0.35-0.10)*rand;
    amp = 0.4 + 0.6*rand;
    spot = amp * exp(-((X-x0).^2 + (Y-y0).^2)/(2*sigma_spot^2));
    gt = gt + spot;
end

% normalize to [0,1]
p1 = prctile(gt(:), 1);
p99 = prctile(gt(:), 99);
gt = (gt - p1) / (p99 - p1 + eps);
gt = min(max(gt,0),1);

% save outputs
save('gt_clean.mat','gt','px_um','fov_x_um','fov_y_um');
imwrite(im2uint8(gt), 'gt_clean.png');

% display with scale bar
figure; imagesc(x,y,gt); colormap gray; axis image off; set(gca,'YDir','normal');
hold on;
rectangle('Position',[-fov_x_um/2+1, -fov_y_um/2+1, 5, 0.4], ...
          'FaceColor','w','EdgeColor','none');
text(-fov_x_um/2+3.5, -fov_y_um/2+2, '5 µm', ...
     'Color','w','HorizontalAlignment','center','FontSize',10);
hold off;

% ---------------- helper function ----------------
function g = gabor_patch(X, Y, x0, y0, theta, f_cyc_um, sigma_um, contrast, phase)
    ct = cos(theta); st = sin(theta);
    Xr =  (X - x0)*ct + (Y - y0)*st;
    Yr = -(X - x0)*st + (Y - y0)*ct;
    env = exp(-(Xr.^2 + Yr.^2)/(2*sigma_um^2));
    carrier = cos(2*pi*f_cyc_um.*Xr + phase);
    g = contrast .* (env .* carrier);
end


