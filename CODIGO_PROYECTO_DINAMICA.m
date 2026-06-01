%% ========================================================
%  MECANISMO BIELA-MANIVELA — Cinemática y Cinética
%  Puntos A (fijo), B (extremo manivela), C (extremo biela)
%  Mecánica 2 · Dinámica
%% ========================================================
clc; clear; close all;

%% ════════════════════════════════════════════════════════
%  DATOS DEL MECANISMO  ←  MODIFICAR AQUÍ
%% ════════════════════════════════════════════════════════
r1       = 0.03;      % [m]      longitud manivela AB
r2       = 0.07;      % [m]      longitud biela    BC
omega1   = 8.108;         % [rad/s]  velocidad angular manivela (de Tracker)
alpha1   = 0;         % [rad/s²] aceleración angular manivela (constante)
d        = 0;         % [m]      offset vertical guía respecto a A

m1       = 0.00055;      % [kg]     masa manivela
m2       = 0.001035;      % [kg]     masa biela
m3       = 0.00038;      % [kg]     masa deslizador / llanta
I1       = 4.13e-11;      % [kg·m²]  inercia manivela respecto a G1
I2       = 4.23e-10;    % [kg·m²]  inercia biela   respecto a G2
g        = 9.81;      % [m/s²]

% Seis posiciones angulares de la manivela [°]
theta_deg = [0, 60, 120, 180, 240, 300];
theta_rad = deg2rad(theta_deg);
n = length(theta_rad);

%% ════════════════════════════════════════════════════════
%  PREASIGNACIÓN
%% ════════════════════════════════════════════════════════
phi_deg  = zeros(1,n);
rBx=zeros(1,n); rBy=zeros(1,n); rCx=zeros(1,n);

% Velocidades
vBx=zeros(1,n); vBy=zeros(1,n); vB_mag=zeros(1,n);
vCx=zeros(1,n); vC_mag=zeros(1,n);
omega2=zeros(1,n);

% Aceleraciones
aBx=zeros(1,n); aBy=zeros(1,n); aB_mag=zeros(1,n);
aCx=zeros(1,n); aC_mag=zeros(1,n);
alpha2=zeros(1,n);

% Centros de masa
aG1x=zeros(1,n); aG1y=zeros(1,n);
aG2x=zeros(1,n); aG2y=zeros(1,n);

% Reacciones
Ax=zeros(1,n); Ay=zeros(1,n); FA=zeros(1,n);
Bx=zeros(1,n); By=zeros(1,n); FB=zeros(1,n);
Cy=zeros(1,n);
FBCx=zeros(1,n); FBCy=zeros(1,n);

%% ════════════════════════════════════════════════════════
%  BUCLE PRINCIPAL
%% ════════════════════════════════════════════════════════
fprintf('\n╔══════════════════════════════════════════════════════════════════╗\n')
fprintf(  '║       BIELA-MANIVELA — Cinemática + Cinética · 6 Posiciones    ║\n')
fprintf(  '╚══════════════════════════════════════════════════════════════════╝\n\n')

for i = 1:n
    th  = theta_rad(i);
    ct  = cos(th); st = sin(th);

    %% ── POSICIONES ──────────────────────────────────────
    rBx(i) = r1*ct;
    rBy(i) = r1*st;

    sin_phi = (r1*st - d) / r2;
    if abs(sin_phi) > 1
        warning('θ=%.0f°: configuración imposible', theta_deg(i)); continue
    end
    phi      = asin(sin_phi);
    phi_deg(i) = rad2deg(phi);
    cp = cos(phi); sp = sin(phi);

    rCx(i) = rBx(i) + r2*cp;          % y_C = 0 siempre

    %% ── VELOCIDADES ─────────────────────────────────────
    % v_B = omega1 × r_AB
    vBx(i)    = -omega1*r1*st;
    vBy(i)    =  omega1*r1*ct;
    vB_mag(i) =  omega1*r1;            % |v_B| = omega1*r1 (constante)

    % omega2 desde v_Cy = 0
    omega2(i) = -vBy(i) / (r2*cp);

    % v_C
    vCx(i)    = vBx(i) + omega2(i)*(-r2*sp);   % componente x
    % v_Cy = vBy + omega2*r2*cp = 0 por construcción
    vC_mag(i) = abs(vCx(i));

    %% ── ACELERACIONES ───────────────────────────────────
    % a_B = alpha1×r_AB − omega1²·r_AB
    aBx(i)    = alpha1*(-r1*st) - omega1^2*(r1*ct);
    aBy(i)    = alpha1*( r1*ct) - omega1^2*(r1*st);
    aB_mag(i) = norm([aBx(i), aBy(i)]);

    % alpha2 desde a_Cy = 0:
    %   0 = aBy + alpha2*r2*cp − omega2²*r2*sp
    alpha2(i) = (-aBy(i) + omega2(i)^2*r2*sp) / (r2*cp);

    % a_C
    aCx(i)    = aBx(i) + alpha2(i)*(-r2*sp) - omega2(i)^2*(r2*cp);
    aC_mag(i) = abs(aCx(i));

    %% ── ACELERACIONES DE CENTROS DE MASA ────────────────
    % G1 = mitad de AB
    aG1x(i) = alpha1*(-r1/2*st) - omega1^2*(r1/2*ct);
    aG1y(i) = alpha1*( r1/2*ct) - omega1^2*(r1/2*st);

    % G2 = mitad de BC  (respecto a A)
    aG2x(i) = aBx(i) + alpha2(i)*(-r2/2*sp) - omega2(i)^2*(r2/2*cp);
    aG2y(i) = aBy(i) + alpha2(i)*( r2/2*cp) - omega2(i)^2*(-r2/2*sp);

    %% ── CINÉTICA — Newton-Euler (cascada) ───────────────
    % Cuerpo 3: deslizador C
    FBCx(i) = -m3*aCx(i);

    % Momentos respecto a B en cuerpo 2 → FBCy
    % ΣM_B = 0:
    %  -FBCy*r2*cp - FBCx*r2*sp - m2*g*(r2/2)*cp
    %  = I2*alpha2 + m2*aG2x*(r2/2)*sp - m2*aG2y*(r2/2)*cp  ... + momento de FBCx sobre G2
    % Reorganizando:
    num = -I2*alpha2(i) ...
          - m2*g*(r2/2)*cp ...
          + m3*aCx(i)*r2*sp ...
          - m2*aG2x(i)*(r2/2)*sp ...
          + m2*aG2y(i)*(r2/2)*cp;
    FBCy(i) = num / (r2*cp);

    % Reacción guía sobre deslizador
    Cy(i) = m3*g + FBCy(i);

    % Fuerzas en pin B (que biela ejerce sobre manivela, y viceversa)
    Bx(i) = m2*aG2x(i) + FBCx(i);
    By(i) = m2*aG2y(i) + m2*g + FBCy(i);
    FB(i) = norm([Bx(i), By(i)]);

    % Fuerzas en pin A (reacciones del motor)
    Ax(i) = m1*aG1x(i) + Bx(i);
    Ay(i) = m1*aG1y(i) + m1*g + By(i);
    FA(i) = norm([Ax(i), Ay(i)]);

    %% ── CONSOLA ─────────────────────────────────────────
    fprintf('┌───────────────────────────────────────────────────────────┐\n')
    fprintf('│  Posición %d — θ₁ = %3.0f°  |  φ = %7.3f°               │\n', i, theta_deg(i), phi_deg(i))
    fprintf('├────────────────────────┬──────────────────────────────────┤\n')
    fprintf('│  CINEMÁTICA            │  CINÉTICA                        │\n')
    fprintf('├────────────────────────┼──────────────────────────────────┤\n')
    fprintf('│  |v_B|  = %7.4f m/s │  A = [%7.3f, %7.3f] N      │\n', vB_mag(i), Ax(i), Ay(i))
    fprintf('│  |v_C|  = %7.4f m/s │  |F_A| = %7.3f N             │\n', vC_mag(i), FA(i))
    fprintf('│  ω_BC   = %7.4f r/s │  B = [%7.3f, %7.3f] N      │\n', omega2(i), Bx(i), By(i))
    fprintf('│  |a_B|  = %7.3f m/s²│  |F_B| = %7.3f N             │\n', aB_mag(i), FB(i))
    fprintf('│  |a_C|  = %7.3f m/s²│  C_y   = %7.3f N             │\n', aC_mag(i), Cy(i))
    fprintf('│  α_BC   = %7.3f r/s²│                                  │\n', alpha2(i))
    fprintf('└────────────────────────┴──────────────────────────────────┘\n\n')
end

%% ════════════════════════════════════════════════════════
%  CONFIGURACIÓN ESTÉTICA
%% ════════════════════════════════════════════════════════
set(0,'DefaultAxesFontName','Consolas','DefaultAxesFontSize',10);
set(0,'DefaultFigureColor',  [0.07 0.09 0.12]);
set(0,'DefaultAxesColor',    [0.08 0.10 0.15]);
set(0,'DefaultAxesXColor',   [0.60 0.65 0.80]);
set(0,'DefaultAxesYColor',   [0.60 0.65 0.80]);
set(0,'DefaultAxesGridColor',[0.25 0.28 0.38]);
set(0,'DefaultAxesGridAlpha', 0.5);
set(0,'DefaultTextColor',    [0.90 0.92 1.00]);

c1=[0.31 0.56 0.97]; c2=[0.49 0.91 0.78]; c3=[0.97 0.64 0.31];
c4=[0.97 0.44 0.44]; c5=[0.77 0.49 0.97]; c6=[0.97 0.85 0.31];
lw=2; ms=7; td=theta_deg;

function h = mkplot(x,y,clr,lw,ms,mk,ylbl,ttl,td)
    h = plot(x,y,['-',mk],'Color',clr,'LineWidth',lw,...
             'MarkerSize',ms,'MarkerFaceColor',clr);
    ylabel(ylbl,'Color',[0.6 0.65 0.8])
    title(ttl,'Color',[0.9 0.92 1],'FontWeight','normal')
    grid on; box off; xticks(td);
    xlim([td(1)-10, td(end)+10])
end

%% ════════════════════════════════════════════════════════
%  FIGURA 1 — Velocidad angular y aceleración angular
%             de cada eslabón vs θ₁
%% ════════════════════════════════════════════════════════
figure('Name','Fig 1 — Velocidades y Aceleraciones Angulares','NumberTitle','off')

subplot(2,2,1)
    plot(td, omega1*ones(1,n),'-o','Color',c1,'LineWidth',lw,...
         'MarkerSize',ms,'MarkerFaceColor',c1)
    ylabel('\omega_1  (rad/s)','Color',[0.6 0.65 0.8])
    title('Vel. angular — Manivela AB','Color',[0.9 0.92 1],'FontWeight','normal')
    grid on; box off; xticks(td)
    ylim([0, omega1*1.5])
    xlim([td(1)-10, td(end)+10])

subplot(2,2,2)
    plot(td, omega2,'-s','Color',c2,'LineWidth',lw,...
         'MarkerSize',ms,'MarkerFaceColor',c2)
    ylabel('\omega_2  (rad/s)','Color',[0.6 0.65 0.8])
    title('Vel. angular — Biela BC','Color',[0.9 0.92 1],'FontWeight','normal')
    grid on; box off; xticks(td)
    xlim([td(1)-10, td(end)+10])

subplot(2,2,3)
    plot(td, alpha1*ones(1,n),'-o','Color',c3,'LineWidth',lw,...
         'MarkerSize',ms,'MarkerFaceColor',c3)
    ylabel('\alpha_1  (rad/s²)','Color',[0.6 0.65 0.8])
    xlabel('\theta_1  (°)','Color',[0.6 0.65 0.8])
    title('Acel. angular — Manivela AB','Color',[0.9 0.92 1],'FontWeight','normal')
    grid on; box off; xticks(td)
    ylim([-1, 1])
    xlim([td(1)-10, td(end)+10])

subplot(2,2,4)
    plot(td, alpha2,'-s','Color',c4,'LineWidth',lw,...
         'MarkerSize',ms,'MarkerFaceColor',c4)
    ylabel('\alpha_2  (rad/s²)','Color',[0.6 0.65 0.8])
    xlabel('\theta_1  (°)','Color',[0.6 0.65 0.8])
    title('Acel. angular — Biela BC','Color',[0.9 0.92 1],'FontWeight','normal')
    grid on; box off; xticks(td)
    xlim([td(1)-10, td(end)+10])

sgtitle('Velocidad y Aceleración Angular — Eslabones AB y BC',...
        'FontSize',13,'Color',[0.9 0.92 1])

%% ════════════════════════════════════════════════════════
%  FIGURA 2 — Velocidad total de extremos vs θ₁
%% ════════════════════════════════════════════════════════
figure('Name','Fig 2 — Velocidad Total de Extremos','NumberTitle','off')

subplot(2,1,1)
    plot(td, vB_mag,'-o','Color',c1,'LineWidth',lw,...
         'MarkerSize',ms,'MarkerFaceColor',c1)
    ylabel('|v_B|  (m/s)','Color',[0.6 0.65 0.8])
    title('Velocidad total — Punto B  (extremo manivela)','Color',[0.9 0.92 1],'FontWeight','normal')
    grid on; box off; xticks(td)
    ylim([0, max(vB_mag)*1.4])
    xlim([td(1)-10, td(end)+10])

subplot(2,1,2)
    plot(td, vC_mag,'-s','Color',c2,'LineWidth',lw,...
         'MarkerSize',ms,'MarkerFaceColor',c2)
    ylabel('|v_C|  (m/s)','Color',[0.6 0.65 0.8])
    xlabel('\theta_1  (°)','Color',[0.6 0.65 0.8])
    title('Velocidad total — Punto C  (corredera / llanta)','Color',[0.9 0.92 1],'FontWeight','normal')
    grid on; box off; xticks(td)
    xlim([td(1)-10, td(end)+10])

sgtitle('Velocidad Total de Extremos vs \theta_1',...
        'FontSize',13,'Color',[0.9 0.92 1])

%% ════════════════════════════════════════════════════════
%  FIGURA 3 — Aceleración total de extremos vs θ₁
%% ════════════════════════════════════════════════════════
figure('Name','Fig 3 — Aceleración Total de Extremos','NumberTitle','off')

subplot(2,1,1)
    plot(td, aB_mag,'-o','Color',c3,'LineWidth',lw,...
         'MarkerSize',ms,'MarkerFaceColor',c3)
    ylabel('|a_B|  (m/s²)','Color',[0.6 0.65 0.8])
    title('Aceleración total — Punto B  (extremo manivela)','Color',[0.9 0.92 1],'FontWeight','normal')
    grid on; box off; xticks(td)
    xlim([td(1)-10, td(end)+10])

subplot(2,1,2)
    plot(td, aC_mag,'-s','Color',c4,'LineWidth',lw,...
         'MarkerSize',ms,'MarkerFaceColor',c4)
    ylabel('|a_C|  (m/s²)','Color',[0.6 0.65 0.8])
    xlabel('\theta_1  (°)','Color',[0.6 0.65 0.8])
    title('Aceleración total — Punto C  (corredera / llanta)','Color',[0.9 0.92 1],'FontWeight','normal')
    grid on; box off; xticks(td)
    xlim([td(1)-10, td(end)+10])

sgtitle('Aceleración Total de Extremos vs \theta_1',...
        'FontSize',13,'Color',[0.9 0.92 1])

%% ════════════════════════════════════════════════════════
%  FIGURA 4 — Fuerzas en apoyo A vs θ₁
%% ════════════════════════════════════════════════════════
figure('Name','Fig 4 — Fuerzas en Apoyo A','NumberTitle','off')

subplot(3,1,1)
    plot(td, Ax,'-o','Color',c1,'LineWidth',lw,...
         'MarkerSize',ms,'MarkerFaceColor',c1)
    ylabel('A_x  (N)','Color',[0.6 0.65 0.8])
    title('Componente X — Reacción en A','Color',[0.9 0.92 1],'FontWeight','normal')
    grid on; box off; xticks(td); xlim([td(1)-10, td(end)+10])

subplot(3,1,2)
    plot(td, Ay,'-s','Color',c2,'LineWidth',lw,...
         'MarkerSize',ms,'MarkerFaceColor',c2)
    ylabel('A_y  (N)','Color',[0.6 0.65 0.8])
    title('Componente Y — Reacción en A','Color',[0.9 0.92 1],'FontWeight','normal')
    grid on; box off; xticks(td); xlim([td(1)-10, td(end)+10])

subplot(3,1,3)
    plot(td, FA,'-^','Color',c4,'LineWidth',lw,...
         'MarkerSize',ms,'MarkerFaceColor',c4)
    ylabel('|F_A|  (N)','Color',[0.6 0.65 0.8])
    xlabel('\theta_1  (°)','Color',[0.6 0.65 0.8])
    title('Magnitud total — Reacción en A','Color',[0.9 0.92 1],'FontWeight','normal')
    grid on; box off; xticks(td); xlim([td(1)-10, td(end)+10])

sgtitle('Fuerzas de Reacción — Apoyo A (pin fijo motor)',...
        'FontSize',13,'Color',[0.9 0.92 1])

%% ════════════════════════════════════════════════════════
%  FIGURA 5 — Fuerzas en pin B vs θ₁
%% ════════════════════════════════════════════════════════
figure('Name','Fig 5 — Fuerzas en Pin B','NumberTitle','off')

subplot(3,1,1)
    plot(td, Bx,'-o','Color',c3,'LineWidth',lw,...
         'MarkerSize',ms,'MarkerFaceColor',c3)
    ylabel('B_x  (N)','Color',[0.6 0.65 0.8])
    title('Componente X — Reacción en B','Color',[0.9 0.92 1],'FontWeight','normal')
    grid on; box off; xticks(td); xlim([td(1)-10, td(end)+10])

subplot(3,1,2)
    plot(td, By,'-s','Color',c5,'LineWidth',lw,...
         'MarkerSize',ms,'MarkerFaceColor',c5)
    ylabel('B_y  (N)','Color',[0.6 0.65 0.8])
    title('Componente Y — Reacción en B','Color',[0.9 0.92 1],'FontWeight','normal')
    grid on; box off; xticks(td); xlim([td(1)-10, td(end)+10])

subplot(3,1,3)
    plot(td, FB,'-^','Color',c4,'LineWidth',lw,...
         'MarkerSize',ms,'MarkerFaceColor',c4)
    ylabel('|F_B|  (N)','Color',[0.6 0.65 0.8])
    xlabel('\theta_1  (°)','Color',[0.6 0.65 0.8])
    title('Magnitud total — Reacción en B','Color',[0.9 0.92 1],'FontWeight','normal')
    grid on; box off; xticks(td); xlim([td(1)-10, td(end)+10])

sgtitle('Fuerzas de Reacción — Pin B (unión manivela-biela)',...
        'FontSize',13,'Color',[0.9 0.92 1])

%% ════════════════════════════════════════════════════════
%  FIGURA 6 — Fuerza normal en corredera C vs θ₁
%% ════════════════════════════════════════════════════════
figure('Name','Fig 6 — Fuerza en Corredera C','NumberTitle','off')

plot(td, Cy,'-o','Color',c2,'LineWidth',lw,...
     'MarkerSize',ms,'MarkerFaceColor',c2)
ylabel('C_y  (N)','Color',[0.6 0.65 0.8])
xlabel('\theta_1  (°)','Color',[0.6 0.65 0.8])
title('Fuerza normal en corredera C (guía) vs \theta_1',...
      'Color',[0.9 0.92 1],'FontWeight','normal')
grid on; box off; xticks(td); xlim([td(1)-10, td(end)+10])
sgtitle('Fuerza de Reacción — Corredera C',...
        'FontSize',13,'Color',[0.9 0.92 1])

%% ════════════════════════════════════════════════════════
%  TABLA RESUMEN FINAL
%% ════════════════════════════════════════════════════════
fprintf('\n╔═══════════════════════════════════════════════════════════════════════════════════════╗\n')
fprintf(  '║                    TABLA RESUMEN CINEMÁTICA — 6 POSICIONES                         ║\n')
fprintf(  '╠══════╦════════╦══════════╦══════════╦═══════════╦════════════╦══════════╦═══════════╣\n')
fprintf(  '║ Pos. ║  θ₁°  ║  φ°      ║  ω₂ r/s  ║  α₂ r/s² ║  |v_B| m/s║  |v_C|  ║  |a_B|   ║\n')
fprintf(  '╠══════╬════════╬══════════╬══════════╬════════════╬══════════╬══════════╬═══════════╣\n')
for i = 1:n
    fprintf('║  %d   ║  %3.0f   ║ %8.3f ║ %8.4f ║ %10.3f ║ %8.4f ║ %8.4f ║ %9.3f ║\n',...
        i,theta_deg(i),phi_deg(i),omega2(i),alpha2(i),vB_mag(i),vC_mag(i),aB_mag(i))
end
fprintf(  '╚══════╩════════╩══════════╩══════════╩════════════╩══════════╩══════════╩═══════════╝\n\n')

fprintf('╔═══════════════════════════════════════════════════════════════════╗\n')
fprintf(  '║              TABLA RESUMEN CINÉTICA — 6 POSICIONES               ║\n')
fprintf(  '╠══════╦════════╦══════════╦══════════╦═══════════╦═══════════════╣\n')
fprintf(  '║ Pos. ║  θ₁°  ║  |F_A| N ║  |F_B| N ║   C_y  N  ║  α₂  rad/s²  ║\n')
fprintf(  '╠══════╬════════╬══════════╬══════════╬═══════════╬═══════════════╣\n')
for i = 1:n
    fprintf('║  %d   ║  %3.0f   ║ %8.3f ║ %8.3f ║ %9.3f ║ %13.3f ║\n',...
        i,theta_deg(i),FA(i),FB(i),Cy(i),alpha2(i))
end
fprintf(  '╚══════╩════════╩══════════╩══════════╩═══════════╩═══════════════╝\n\n')
fprintf('  ω₁ = %.2f rad/s  |  r₁ = %.4f m  |  r₂ = %.4f m\n', omega1, r1, r2)
fprintf('  m₁ = %.4f kg    |  m₂ = %.4f kg  |  m₃ = %.4f kg\n\n', m1, m2, m3)