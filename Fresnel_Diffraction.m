%% Fresnel Diffraction through a Rectangular Slit
% Name: Harsh Ravindra Gharote
% Roll No: 250121016

%% 1. Physical parameters
lambda = 532e-9;                  % Wavelength (m)
a = 1e-3;                         % Rectangular aperture width (m)
b = 0.6e-3;                       % Rectangular aperture height (m)
N = 128;                          % Grid size (N x N), N=512 only for Intensity(dB) & FT[U(x,y,z)]
dx = 10e-6;                       % Sampling interval (m)
z_array = [25e-3, 50e-3, 100e-3]; % Propagation distances (m)
k = 2 * pi / lambda;              % Wavenumber (rad/m)

%% 2. Coordinate grids
L = N * dx;                       % Total physical grid size (m)
x = (-N/2 : N/2-1) * dx;          % Spatial vector (m)
y = x;                            
[X, Y] = meshgrid(x, y);          % 2D spatial grids

%% 3. Rectangular aperture
U0 = zeros(N, N);                 % Initialize optical field
U0(abs(X) <= a/2 & abs(Y) <= b/2) = 1;

%% 4. Plot of the rectangular aperture
fig1 = figure('Name', 'Aperture', 'Position', [50, 500, 400, 300]);
imagesc(x*1e3, y*1e3, U0);
colormap(gray);
axis image;
title('Rectangular Aperture');
xlabel('x (mm)');
ylabel('y (mm)');
colorbar;

% Save Aperture plot
saveas(fig1, 'Rectangular_Aperture.png');

%% 5. Spatial-frequency grids
df = 1 / L;                       % Frequency sampling interval (1/m)
fx = (-N/2 : N/2-1) * df;         % Spatial-frequency vector (1/m)
fy = fx;
[FX, FY] = meshgrid(fx, fy);      % 2D frequency grids

%% Initial energy for conservation check
E_initial = sum(abs(U0(:)).^2);

%% Initialize figures for the loop
fig2 = figure('Name', '2D Linear Intensity', 'Position', [50, 100, 1200, 350]);
fig3 = figure('Name', '1D Intensity Profiles', 'Position', [50, -350, 1200, 600]);
fig4 = figure('Name', '2D Intensity (dB)', 'Position', [100, 150, 1200, 350]);
fig5 = figure('Name', '3D Intensity Surface', 'Position', [100, -300, 1200, 400]);
fig6 = figure('Name', 'Spatial-Frequency Spectrum (Magnitude)', 'Position', [150, 200, 1200, 350]);
fig7 = figure('Name', 'Spatial-Frequency Spectrum (Phase)', 'Position', [150, -250, 1200, 350]);

fprintf('=== Simulation Parameters & Results ===\n');
fprintf('Wavelength: %.1f nm | Aperture: %.1f mm x %.1f mm\n', lambda*1e9, a*1e3, b*1e3);
fprintf('Grid: %dx%d | Sampling: %.1f um\n', N, N, dx*1e6);
fprintf('Initial discrete optical energy: %g\n\n', E_initial);

%% Loop over propagation distances
for idx = 1:length(z_array)
    z = z_array(idx);
    
    %% 6. Fresnel transfer function
    H = exp(1i * k * z) .* exp(-1i * pi * lambda * z * (FX.^2 + FY.^2));
    
    %% 7. Propagate the optical field using the 2D FFT
    U_freq = fftshift(fft2(ifftshift(U0)));
    Uz_freq = U_freq .* H;
    Uz = fftshift(ifft2(ifftshift(Uz_freq)));
    
    %% 8. Normalized intensity
    I = abs(Uz).^2;
    I_norm = I / max(I(:));
    
    %% 9. 2D Diffraction intensity patterns (Linear)
    figure(fig2);
    subplot(1, 3, idx);
    imagesc(x*1e3, y*1e3, I_norm);
    colormap(hot);
    axis image;
    title(sprintf('Linear z = %d mm', z*1e3));
    xlabel('x (mm)'); ylabel('y (mm)');
    colorbar;
    
    %% 10. Horizontal and vertical intensity profiles
    center_idx = N/2 + 1;
    I_horizontal = I_norm(center_idx, :); 
    I_vertical = I_norm(:, center_idx);   
    
    figure(fig3); 
    subplot(2, 3, idx); % Horizontal
    plot(x*1e3, I_horizontal, 'r', 'LineWidth', 1.5);
    title(sprintf('Horizontal (z = %d mm)', z*1e3));
    xlabel('x (mm)'); ylabel('Norm. Intensity');
    grid on; axis tight; ylim([0 1.1]);
    
    subplot(2, 3, idx+3); % Vertical
    plot(y*1e3, I_vertical, 'b', 'LineWidth', 1.5);
    title(sprintf('Vertical (z = %d mm)', z*1e3));
    xlabel('y (mm)'); ylabel('Norm. Intensity');
    grid on; axis tight; ylim([0 1.1]);

    %% 11. 2D Diffraction intensity patterns (Log Scale)
    I_log = 10 * log10(I_norm + 1e-15);
    
    figure(fig4);
    subplot(1, 3, idx);
    imagesc(x*1e3, y*1e3, I_log);
    colormap(fig4, 'jet');
    axis image;
    title(sprintf('Log Scale z = %d mm', z*1e3));
    xlabel('x (mm)'); ylabel('y (mm)');
    cb = colorbar; cb.Label.String = 'Intensity (dB)';

    %% 12. 3D surface intensity plot
    figure(fig5);
    subplot(1, 3, idx);
    surf(x*1e3, y*1e3, I_norm, 'EdgeColor', 'none');
    colormap(fig5, hot);
    view(45, 45); % 3D viewing angle
    title(sprintf('3D Surface z = %d mm', z*1e3));
    xlabel('x (mm)'); ylabel('y (mm)'); zlabel('Intensity');
    axis tight;
    
    %% 13. Plot Spatial-Frequency Spectrum F{U(x,y,z)}
    % Magnitude of F{U} in dB
    Uz_freq_mag = 10 * log10(abs(Uz_freq).^2 / max(abs(Uz_freq(:)).^2) + 1e-15);
    
    figure(fig6);
    subplot(1, 3, idx);
    imagesc(fx, fy, Uz_freq_mag);
    colormap(fig6, 'jet');
    axis image;
    title(sprintf('Spectrum Mag (z = %d mm)', z*1e3));
    xlabel('f_x (1/m)'); ylabel('f_y (1/m)');
    cb = colorbar; cb.Label.String = 'Magnitude (dB)';
    
    % Phase of F{U}
    figure(fig7);
    subplot(1, 3, idx);
    imagesc(fx, fy, angle(Uz_freq));
    colormap(fig7, 'hsv'); % HSV is ideal for phase as it wraps circularly
    axis image;
    title(sprintf('Spectrum Phase (z = %d mm)', z*1e3));
    xlabel('f_x (1/m)'); ylabel('f_y (1/m)');
    cb = colorbar; cb.Label.String = 'Phase (rad)';

    %% 14. Fresnel numbers & Energy
    NFx = a^2 / (4 * lambda * z);
    NFy = b^2 / (4 * lambda * z);
    E_final = sum(I(:)); 
    
    % Results for the current distance
    fprintf('--- Propagation Distance z = %d mm ---\n', z*1e3);
    fprintf('Fresnel Number NFx: %.2f\n', NFx);
    fprintf('Fresnel Number NFy: %.2f\n', NFy);
    fprintf('Final discrete optical energy: %g (Ratio: %.5f)\n\n', E_final, E_final / E_initial);
end

%% 15. Save multi-plot figures locally (excluding 3D plot)
saveas(fig2, '2D_Linear_Intensity.png');
saveas(fig3, '1D_Intensity_Profiles.png');
saveas(fig4, '2D_Intensity_Log.png');
saveas(fig6, 'Spatial_Frequency_Magnitude.png');
saveas(fig7, 'Spatial_Frequency_Phase.png');