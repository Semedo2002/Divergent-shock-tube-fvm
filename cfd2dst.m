% =========================================================================
% 2D SYMMETRIC SHOCK TUBE SIMULATION 
% Method: Stabilized MacCormack 
% Geometry: Symmetric Diverging Nozzle 
% =========================================================================

clearvars; clc; close all;

% -------------------------------------------------------------------------
% 1. CONFIGURATION
% -------------------------------------------------------------------------
% Domain
L = 0.4;                % Length (m)
H_inlet = 0.05;         % Total Inlet Height (m)
Area_Ratio = 2.0;       % Exit/Inlet Area Ratio
Nx = 100;               % Grid points in X
Ny = 40;                % Grid points in Y
t_final = 10.0e-4;       % Simulation time

% CFL CONDITION ---
% The time step 'dt' is calculated dynamically based on this value.
% CFL = 0.5   : Safe, stable choice .
% CFL < 0.5   : Smaller time steps, more stable but slower simulation.
% CFL > 0.8   : Larger time steps ,Faster, but might be crashing).
CFL = 0.5;              

% Gas Properties
gamma = 1.4;
R_gas = 287;

% Artificial Viscosity (Damping to prevent crashing at shocks)
Cx = 0.8; 
Cy = 0.8;

% -------------------------------------------------------------------------
% 2.GRID 
% -------------------------------------------------------------------------
x_1d = linspace(-L/2, L/2, Nx);
y_1d = linspace(-0.5, 0.5, Ny); 

[X, Y] = meshgrid(x_1d, y_1d);

% h(x)
h_inlet_half = H_inlet / 2;
h_x = ones(size(x_1d)) * h_inlet_half;

% Slope
H_exit_half = h_inlet_half * Area_Ratio;
slope = (H_exit_half - h_inlet_half) / (L/2);

for i = 1:Nx
    if x_1d(i) > 0
        h_x(i) = h_inlet_half + slope * x_1d(i);
    else
        h_x(i) = h_inlet_half;
    end
end

% Grid
for i = 1:Nx
    total_h = 2 * h_x(i);
    Y(:, i) = Y(:, i) * total_h;
end

dx = L / (Nx - 1);
dy = 1 / (Ny - 1); % Logical dy

% -------------------------------------------------------------------------
% 3. INITIAL CONDITIONS
% -------------------------------------------------------------------------
P_driver = 500000;  rho_driver = 1.25;
P_driven = 50000;   rho_driven = 0.125;

rho = zeros(Ny, Nx);
u   = zeros(Ny, Nx);
v   = zeros(Ny, Nx);
p   = zeros(Ny, Nx);

for i = 1:Nx
    if x_1d(i) <= 0
        rho(:, i) = rho_driver;
        p(:, i)   = P_driver;
    else
        rho(:, i) = rho_driven;
        p(:, i)   = P_driven;
    end
end

e = p ./ ((gamma - 1) * rho);
E = rho .* (e + 0.5 * (u.^2 + v.^2));

% Conservative Variables
U1 = rho;
U2 = rho .* u;
U3 = rho .* v;
U4 = E;

% -------------------------------------------------------------------------
% 4. MAIN SOLVER 
% -------------------------------------------------------------------------
current_time = 0;
iter = 0;
figure('Name', 'Symmetric 2D Shock Tube Results', 'Color', 'w', 'Position', [100, 50, 900, 900]);

while current_time < t_final
    
    % --- Update Primitives & Safety Check ---
    rho = U1;
    rho(rho < 1e-4) = 1e-4; % Density Floor
    U1 = rho;
    
    u   = U2 ./ rho;
    v   = U3 ./ rho;
    
    % Velocity Clamp so it dont explode)
    speed = sqrt(u.^2 + v.^2);
    mask = speed > 3000;
    if any(mask(:))
        factor = 3000 ./ speed(mask);
        u(mask) = u(mask) .* factor;
        v(mask) = v(mask) .* factor;
        U2 = rho .* u;
        U3 = rho .* v;
    end
    
    E   = U4;
    p   = (gamma - 1) * (E - 0.5 * rho .* (u.^2 + v.^2));
    
    if any(p(:) < 1e-2)
        p(p < 1e-2) = 1e-2;
        E = p / (gamma - 1) + 0.5 * rho .* (u.^2 + v.^2);
        U4 = E;
    end

    a = sqrt(gamma * p ./ rho);
    
    % --- Adaptive Time Step Calculation ---
    % dt = CFL * (dx / max_wave_speed)
    dt = CFL * min(min( dx ./ (abs(u) + a) ));
    
    if current_time + dt > t_final, dt = t_final - current_time; end
    
    U1_old = U1; U2_old = U2; U3_old = U3; U4_old = U4;
    
    % === PREDICTOR STEP ===
    F1 = U2; F2 = U2.^2 ./ U1 + p; F3 = U2 .* U3 ./ U1; F4 = (U4 + p) .* U2 ./ U1;
    G1 = U3; G2 = U2 .* U3 ./ U1; G3 = U3.^2 ./ U1 + p; G4 = (U4 + p) .* U3 ./ U1;
    
    for j = 2:Ny-1
        for i = 1:Nx-1
            U1(j,i) = U1(j,i) - dt/dx*(F1(j,i+1)-F1(j,i)) - dt/dy*(G1(j+1,i)-G1(j,i));
            U2(j,i) = U2(j,i) - dt/dx*(F2(j,i+1)-F2(j,i)) - dt/dy*(G2(j+1,i)-G2(j,i));
            U3(j,i) = U3(j,i) - dt/dx*(F3(j,i+1)-F3(j,i)) - dt/dy*(G3(j+1,i)-G3(j,i));
            U4(j,i) = U4(j,i) - dt/dx*(F4(j,i+1)-F4(j,i)) - dt/dy*(G4(j+1,i)-G4(j,i));
        end
    end
    
    % Boundary Conditions ,Predictor
    wall_slope_top = zeros(1,Nx); wall_slope_top(x_1d>0) = slope;
    wall_slope_bot = zeros(1,Nx); wall_slope_bot(x_1d>0) = -slope;
    
    U3(end, :) = U2(end, :) .* wall_slope_top; 
    U3(1, :)   = U2(1, :)   .* wall_slope_bot;
    
    % === CORRECTOR  ===
    rho_bar = U1; rho_bar(rho_bar<1e-4)=1e-4; U1=rho_bar;
    u_bar = U2./U1; v_bar = U3./U1;
    p_bar = (gamma-1)*(U4 - 0.5*(U2.^2+U3.^2)./U1); p_bar(p_bar<1e-2)=1e-2;
    
    F1 = U2; F2 = U2.^2 ./ U1 + p_bar; F3 = U2 .* U3 ./ U1; F4 = (U4 + p_bar) .* U2 ./ U1;
    G1 = U3; G2 = U2 .* U3 ./ U1; G3 = U3.^2 ./ U1 + p_bar; G4 = (U4 + p_bar) .* U3 ./ U1;
    
    for j = 2:Ny-1
        for i = 2:Nx
            term1 = -dt/dx * (F1(j,i) - F1(j,i-1));
            term2 = -dt/dy * (G1(j,i) - G1(j-1,i));
            U1(j,i) = 0.5 * (U1_old(j,i) + U1(j,i) + term1 + term2);
            
            term1 = -dt/dx * (F2(j,i) - F2(j,i-1));
            term2 = -dt/dy * (G2(j,i) - G2(j-1,i));
            U2(j,i) = 0.5 * (U2_old(j,i) + U2(j,i) + term1 + term2);
            
            term1 = -dt/dx * (F3(j,i) - F3(j,i-1));
            term2 = -dt/dy * (G3(j,i) - G3(j-1,i));
            U3(j,i) = 0.5 * (U3_old(j,i) + U3(j,i) + term1 + term2);
            
            term1 = -dt/dx * (F4(j,i) - F4(j,i-1));
            term2 = -dt/dy * (G4(j,i) - G4(j-1,i));
            U4(j,i) = 0.5 * (U4_old(j,i) + U4(j,i) + term1 + term2);
        end
    end
    
    % === ARTIFICIAL VISCOSITY Damping ===
    for j=2:Ny-1
        for i=2:Nx-1
            pres_xx = abs(p(j,i+1)-2*p(j,i)+p(j,i-1))/(p(j,i+1)+2*p(j,i)+p(j,i-1) + 1e-6);
            pres_yy = abs(p(j+1,i)-2*p(j,i)+p(j-1,i))/(p(j+1,i)+2*p(j,i)+p(j-1,i) + 1e-6);
            
            for k = 1:4
                if k==1, U=U1; elseif k==2, U=U2; elseif k==3, U=U3; else, U=U4; end
                S = Cx * pres_xx * (U(j,i+1)-2*U(j,i)+U(j,i-1)) + ...
                    Cy * pres_yy * (U(j+1,i)-2*U(j,i)+U(j-1,i));
                if k==1, U1(j,i)=U1(j,i)+S; elseif k==2, U2(j,i)=U2(j,i)+S; 
                elseif k==3, U3(j,i)=U3(j,i)+S; else, U4(j,i)=U4(j,i)+S; end
            end
        end
    end
    
    % === BOUNDARY CONDITIONS  ===
    U1(:, 1) = U1(:, 2); U2(:, 1) = U2(:, 2); U3(:, 1) = U3(:, 2); U4(:, 1) = U4(:, 2);
    U1(:, end) = U1(:, end-1); U2(:, end) = U2(:, end-1); U3(:, end) = U3(:, end-1); U4(:, end) = U4(:, end-1);
    U3(end, :) = U2(end, :) .* wall_slope_top;
    U3(1, :)   = U2(1, :)   .* wall_slope_bot;
    
    current_time = current_time + dt;
    iter = iter + 1;
    

    if mod(iter, 20) == 0
        rho_plot = real(U1);
        p_plot   = real((gamma-1)*(U4 - 0.5*(U2.^2+U3.^2)./U1));
        u_mag    = real(sqrt((U2./U1).^2 + (U3./U1).^2));
        
        clf;
        
        %  Density Plot
        subplot(3,1,1);
        contourf(X, Y, rho_plot, 30, 'LineColor', 'none');
        colormap('jet'); colorbar;
        ylabel('Height (m)');
        title(['Density \rho (kg/m^3) at t = ' num2str(current_time, '%.5f')]);
        axis equal; 
        hold on; plot(x_1d, h_x, 'k-', 'LineWidth', 2);
        hold on; plot(x_1d, -h_x, 'k-', 'LineWidth', 2);
        
        %  Pressure Plot
        subplot(3,1,2);
        contourf(X, Y, p_plot, 30, 'LineColor', 'none');
        colormap('jet'); colorbar;
        ylabel('Height (m)');
        title('Pressure P (Pa)');
        axis equal; 
        hold on; plot(x_1d, h_x, 'k-', 'LineWidth', 2);
        hold on; plot(x_1d, -h_x, 'k-', 'LineWidth', 2);

        %  Velocity Plot
        subplot(3,1,3);
        contourf(X, Y, u_mag, 30, 'LineColor', 'none');
        colormap('jet'); colorbar;
        xlabel('Length (m)'); ylabel('Height (m)');
        title('Velocity Magnitude |U| (m/s)');
        axis equal;
        hold on; plot(x_1d, h_x, 'k-', 'LineWidth', 2);
        hold on; plot(x_1d, -h_x, 'k-', 'LineWidth', 2);
        
        drawnow;
    end
end
% =========================================================================
% 7. MESH VIZ 
% =========================================================================
figure('Name', 'Computational Mesh', 'Color', 'w', 'Position', [150, 150, 1000, 400]);

% 1. Plot Vertical Grid Lines (Constant X)
plot(X, Y, 'k-', 'LineWidth', 0.5, 'Color', [0.7 0.7 0.7]); 
hold on;

% 2. Plot Horizontal Grid Lines Constant Y  Streamwise transposed
plot(X', Y', 'k-', 'LineWidth', 1.0, 'Color', 'k');

% 3. Highlight the Wall Boundaries
plot(x_1d, h_x, 'k-', 'LineWidth', 2);
plot(x_1d, -h_x, 'k-', 'LineWidth', 2);

title(['Boundary-Fitted Mesh (' num2str(Nx) ' x ' num2str(Ny) ' cells)']);
xlabel('Length (m)'); ylabel('Height (m)');
axis equal; 
xlim([-L/2, L/2]);
grid off; box on;
text(0, 0, 'Throat', 'HorizontalAlignment', 'center', 'BackgroundColor', 'w');
% =========================================================================
% 8. CENTERLINE PLOTS
% =========================================================================

%Centerline of the tube
mid_y = round(Ny / 2);

% Extract Centerline Data
rho_center = real(U1(mid_y, :));
u_center   = real(U2(mid_y, :) ./ U1(mid_y, :));
v_center   = real(U3(mid_y, :) ./ U1(mid_y, :));
E_center   = real(U4(mid_y, :));
p_center   = (gamma - 1) * (E_center - 0.5 * rho_center .* (u_center.^2 + v_center.^2));
vel_mag_center = sqrt(u_center.^2 + v_center.^2);

figure('Name', 'Centerline Flow Properties', 'Color', 'w', 'Position', [200, 200, 600, 800]);

subplot(3,1,1);
plot(x_1d, rho_center, 'b-', 'LineWidth', 2);
xlabel('Position (m)'); ylabel('Density (kg/m^3)');
title(['Centerline Density at t = ' num2str(current_time, '%.5f') ' s']);
grid on; xline(0, 'k--', 'Throat');

subplot(3,1,2);
plot(x_1d, p_center, 'r-', 'LineWidth', 2);
xlabel('Position (m)'); ylabel('Pressure (Pa)');
title('Centerline Pressure');
grid on; xline(0, 'k--', 'Throat');

subplot(3,1,3);
plot(x_1d, vel_mag_center, 'k-', 'LineWidth', 2);
xlabel('Position (m)'); ylabel('Velocity (m/s)');
title('Centerline Velocity Magnitude');
grid on; xline(0, 'k--', 'Throat');