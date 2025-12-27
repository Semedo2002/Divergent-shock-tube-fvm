clearvars; clc; close all;

% --- Simulation Settings ---
L = 0.4;                
H_inlet = 0.05;         
Area_Ratio = 2.0;       
Nx = 100;               
Ny = 40;                
t_final = 2.5e-4;       
CFL = 0.5;              
gamma = 1.4;
R_gas = 287;

% --- geometrey ---
Nx_node = Nx + 1;
Ny_node = Ny + 1;
x_node = linspace(-L/2, L/2, Nx_node);
y_node_logical = linspace(-0.5, 0.5, Ny_node);
[Xn, Yn] = meshgrid(x_node, y_node_logical);

h_inlet_half = H_inlet / 2;
h_exit_half = h_inlet_half * Area_Ratio;
slope = (h_exit_half - h_inlet_half) / (L/2);
h_x = ones(size(x_node)) * h_inlet_half;
h_x(x_node > 0) = h_inlet_half + slope * x_node(x_node > 0);

for i = 1:Nx_node
    Yn(:, i) = Yn(:, i) * 2 * h_x(i);
end

Xc = 0.5 * (Xn(1:end-1, 1:end-1) + Xn(2:end, 2:end));
Yc = 0.5 * (Yn(1:end-1, 1:end-1) + Yn(2:end, 2:end)); 

Vol = zeros(Ny, Nx);
for j = 1:Ny
    for i = 1:Nx
        x_corners = [Xn(j,i), Xn(j,i+1), Xn(j+1,i+1), Xn(j+1,i)];
        y_corners = [Yn(j,i), Yn(j,i+1), Yn(j+1,i+1), Yn(j+1,i)];
        Vol(j,i) = 0.5 * abs(x_corners(1)*y_corners(2) + x_corners(2)*y_corners(3) + ...
                             x_corners(3)*y_corners(4) + x_corners(4)*y_corners(1) - ...
                             (y_corners(1)*x_corners(2) + y_corners(2)*x_corners(3) + ...
                              y_corners(3)*x_corners(4) + y_corners(4)*x_corners(1)));
    end
end

%% --- ICs ---
P_driver = 500000;  rho_driver = 1.25;
P_driven = 50000;   rho_driven = 0.125;
rho = zeros(Ny, Nx);
u   = zeros(Ny, Nx);
v   = zeros(Ny, Nx);
p   = zeros(Ny, Nx);

for i = 1:Nx
    if Xc(1,i) <= 0
        rho(:, i) = rho_driver;
        p(:, i)   = P_driver;
    else
        rho(:, i) = rho_driven;
        p(:, i)   = P_driven;
    end
end

E = p ./ (gamma - 1) + 0.5 * rho .* (u.^2 + v.^2);
Q = cat(3, rho, rho.*u, rho.*v, E);

% ---  Solver ---
current_time = 0;
iter = 0;
figure('Name', 'Shock Tube Results', 'Color', 'w', 'Position', [100, 100, 1000, 800]);

while current_time < t_final
    
    rho = Q(:,:,1); u = Q(:,:,2)./rho; v = Q(:,:,3)./rho; p = (gamma-1)*(Q(:,:,4) - 0.5*rho.*(u.^2+v.^2));
    a = sqrt(gamma * abs(p) ./ rho);
    
    %  step size on now speed 
    d_size = min(diff(x_node(1:2)), diff(Yn(1:2,1))); 
    max_vel = max(max(sqrt(u.^2 + v.^2) + a));
    dt = CFL * d_size / max_vel;
    if current_time + dt > t_final, dt = t_final - current_time; end
    
    % frward Step sim
    Q0 = Q;
    [Residual] = ComputeResiduals(Q, Nx, Ny, Xn, Yn, Vol, gamma);
    Q1 = Q0 - (dt ./ Vol) .* Residual;
    Q1 = ApplyBCs(Q1, Nx, Ny, slope, Xc);
    
    [Residual] = ComputeResiduals(Q1, Nx, Ny, Xn, Yn, Vol, gamma);
    Q = 0.5 * (Q0 + Q1 - (dt ./ Vol) .* Residual);
    Q = ApplyBCs(Q, Nx, Ny, slope, Xc);
    
    current_time = current_time + dt;
    iter = iter + 1;
    if mod(iter, 20) == 0 || iter == 1
        rho_plot = Q(:,:,1);
        p_plot   = (gamma-1)*(Q(:,:,4) - 0.5*(Q(:,:,2).^2 + Q(:,:,3).^2)./Q(:,:,1));
        vel_mag  = sqrt((Q(:,:,2)./Q(:,:,1)).^2 + (Q(:,:,3)./Q(:,:,1)).^2);
        
        clf;
        subplot(3,1,1);
        pcolor(Xn, Yn, [rho_plot nan(Ny,1); nan(1,Nx+1)]); shading interp;
        colormap('jet'); colorbar; axis equal;
        title(['Density at t = ' num2str(current_time, '%.5e')]);
        
        subplot(3,1,2);
        pcolor(Xn, Yn, [p_plot nan(Ny,1); nan(1,Nx+1)]); shading interp;
        colorbar; axis equal;
        title('Pressure');
        
        subplot(3,1,3);
        pcolor(Xn, Yn, [vel_mag nan(Ny,1); nan(1,Nx+1)]); shading interp;
        colorbar; axis equal;
        title('Velocity Magnitude');
        drawnow;
    end
end

% --- Math Funcs ---

function Q = ApplyBCs(Q, Nx, Ny, slope, Xc)
    % Inlet and Outlet
    Q(:, 1, :) = Q(:, 2, :);
    Q(:, end, :) = Q(:, end-1, :);
    
    % Wall 
    idx_div = find(Xc(1,:) > 0);
    u_top = Q(end, idx_div, 2) ./ Q(end, idx_div, 1);
    v_top_new = u_top * slope;
    Q(end, idx_div, 3) = Q(end, idx_div, 1) .* v_top_new;
    
    u_bot = Q(1, idx_div, 2) ./ Q(1, idx_div, 1);
    v_bot_new = u_bot * (-slope);
    Q(1, idx_div, 3) = Q(1, idx_div, 1) .* v_bot_new;
    
    idx_str = find(Xc(1,:) <= 0);
    Q(end, idx_str, 3) = 0;
    Q(1, idx_str, 3) = 0;
end

function [Residual] = ComputeResiduals(Q, Nx, Ny, Xn, Yn, Vol, gamma)
    Residual = zeros(Ny, Nx, 4);
    
    % Vertical face 
    for j = 1:Ny
        for i = 1:Nx+1 
            x1 = Xn(j, i); y1 = Yn(j, i);
            x2 = Xn(j+1, i); y2 = Yn(j+1, i);
            
            ds_x = y2 - y1; 
            ds_y = -(x2 - x1); 
            Area = sqrt(ds_x^2 + ds_y^2);
            nx = ds_x / Area; ny = ds_y / Area;
            
            if i == 1
                UL = squeeze(Q(j, 1, :)); UR = squeeze(Q(j, 1, :));
            elseif i == Nx+1
                UL = squeeze(Q(j, Nx, :)); UR = squeeze(Q(j, Nx, :));
            else
                UL = squeeze(Q(j, i-1, :));
                UR = squeeze(Q(j, i, :));
            end
            
            Flux = RoeFlux(UL, UR, nx, ny, gamma);
            
            if i > 1
                Residual(j, i-1, :) = squeeze(Residual(j, i-1, :)) + Flux * Area;
            end
            if i <= Nx
                Residual(j, i, :) = squeeze(Residual(j, i, :)) - Flux * Area;
            end
        end
    end
    
    % Horizontal face 
    for i = 1:Nx
        for j = 1:Ny+1
            x1 = Xn(j, i); y1 = Yn(j, i);
            x2 = Xn(j, i+1); y2 = Yn(j, i+1);
            
            ds_x = y2 - y1;
            ds_y = -(x2 - x1);
            Area = sqrt(ds_x^2 + ds_y^2);
            nx = ds_x / Area; ny = ds_y / Area;
            
            if j == 1 || j == Ny+1
                if j==1, U_state = squeeze(Q(1, i, :)); else, U_state = squeeze(Q(Ny, i, :)); end
                rho = U_state(1); u = U_state(2)/rho; v = U_state(3)/rho;
                p = (gamma-1)*(U_state(4) - 0.5*rho*(u^2+v^2));
                Flux = [0; p*nx; p*ny; 0];
            else
                UB = squeeze(Q(j-1, i, :)); 
                UT = squeeze(Q(j, i, :));   
                Flux = RoeFlux(UB, UT, nx, ny, gamma);
            end
            
            if j > 1
                Residual(j-1, i, :) = squeeze(Residual(j-1, i, :)) + Flux * Area;
            end
            if j <= Ny
                Residual(j, i, :) = squeeze(Residual(j, i, :)) - Flux * Area;
            end
        end
    end
end

function F = RoeFlux(UL, UR, nx, ny, gamma)
    rL = UL(1); uL = UL(2)/rL; vL = UL(3)/rL; pL = (gamma-1)*(UL(4) - 0.5*rL*(uL^2+vL^2));
    HL = (UL(4) + pL) / rL;
    
    rR = UR(1); uR = UR(2)/rR; vR = UR(3)/rR; pR = (gamma-1)*(UR(4) - 0.5*rR*(uR^2+vR^2));
    HR = (UR(4) + pR) / rR;
    
    VL = uL*nx + vL*ny;
    VR = uR*nx + vR*ny;
    
    % Roe Averageing
    sqrL = sqrt(rL); sqrR = sqrt(rR);
    invD = 1.0 / (sqrL + sqrR);
    
    u = (sqrL*uL + sqrR*uR) * invD;
    v = (sqrL*vL + sqrR*vR) * invD;
    H = (sqrL*HL + sqrR*HR) * invD;
    V = u*nx + v*ny; 
    
    a2 = (gamma-1)*(H - 0.5*(u^2+v^2));
    if a2 <= 0, a2 = 1e-4; end
    a = sqrt(a2);
    
    lam = [V-a; V; V; V+a];
    delta = 0.2 * a;
    for k=1:4
        if abs(lam(k)) < delta
            lam(k) = 0.5*(lam(k)^2/delta + delta);
        else
            lam(k) = abs(lam(k));
        end
    end
    
    dV = VR - VL; dp = pR - pL; dr = rR - rL; du = uR - uL; dv = vR - vL;
    
    %wave vectors
    K1 = [1; u - a*nx; v - a*ny; H - V*a];
    K2 = [1; u; v; 0.5*(u^2+v^2)];
    K3 = [0; -ny; nx; -ny*u + nx*v]; 
    K4 = [1; u + a*nx; v + a*ny; H + V*a];
    
    alpha = zeros(4,1);
    alpha(2) = dr - dp/a2; 
    alpha(3) = (sqrL*sqrR) * ((uR-uL)*(-ny) + (vR-vL)*nx); 
    alpha(1) = (dp - (sqrL*sqrR)*a*dV) / (2*a2);
    alpha(4) = (dp + (sqrL*sqrR)*a*dV) / (2*a2);
    
    FL = [rL*VL; rL*uL*VL + pL*nx; rL*vL*VL + pL*ny; rL*HL*VL];
    FR = [rR*VR; rR*uR*VR + pR*nx; rR*vR*VR + pR*ny; rR*HR*VR];
    
    Diss = abs(lam(1))*alpha(1)*K1 + abs(lam(2))*alpha(2)*K2 + ...
           abs(lam(3))*alpha(3)*K3 + abs(lam(4))*alpha(4)*K4;
       
    F = 0.5 * (FL + FR - Diss);
end