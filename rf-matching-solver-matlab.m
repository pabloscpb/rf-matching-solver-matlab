function result = design_matching(Zs, Zl, f, opts)
% DESIGN_MATCHING Diseña Red A (lumped) y Red B (distributed, Z0=50) para
% que la impedancia vista por el generador sea Zs* (conjugado).
%
% USO:
%   result = design_matching(Zs, Zl, f)
%   result = design_matching(Zs, Zl, f, opts)
%
% ENTRADAS:
%   Zs  - impedancia de fuente (compleja) Zs = Rs + jXs, con Rs>0
%   Zl  - impedancia de carga (compleja) Zl = Rl + jXl, con Rl>0
%   f   - frecuencia de diseño en Hz (escalar)
%   opts - struct con campos opcionales:
%       .Z0 = 50 (característica de TL para Red B)
%       .c  = 3e8 (velocidad de la luz)
%       .plot = true/false (si quiere gráficas)
%       .tol  = tolerancia para verificación (por defecto 1e-3)
%
% SALIDA (struct) contiene:
%   result.Zs, result.Zl, result.f
%   result.RedA: topology, Xseries (ohm), Bshunt (S), Zin_check
%   result.RedB: d (m), l_stub (m), stub_type, Zin_check
%   result.diagnostics (residuales, mensajes)
%
% Nota: diseñamos en frecuencia puntual f. Redes son lossless (reactivas).
%
% Autor: generado por ChatGPT (adaptar/validar en laboratorio)
% Fecha: 2025

% ------------------ parámetros y verificación básica -------------------
if nargin<4, opts = struct(); end
if ~isfield(opts,'Z0'), opts.Z0 = 50; end
if ~isfield(opts,'c'), opts.c = 3e8; end
if ~isfield(opts,'plot'), opts.plot = true; end
if ~isfield(opts,'tol'), opts.tol = 1e-3; end

Z0 = opts.Z0;
c  = opts.c;
omega = 2*pi*f;
beta = omega / c;

% Validaciones básicas
if real(Zs) <= 0 || real(Zl) <= 0
    error('RS y RL deben ser positivos (parte real de Zs y Zl).');
end

% Target impedance (lo que queremos que aparezca en la entrada)
Zt = conj(Zs);  % objetivo: Zin = Zs*

result.Zs = Zs; result.Zl = Zl; result.f = f; result.Z0 = Z0;

% ------------------ RED A: Elementos concentrados (L-network) ----------
% Topología: dos elementos reacivos: una reactancia serie Xs (entre fuente y carga transformada)
% y una susceptancia shunt Bp (a tierra) colocada en el lado de la carga (o la topología invertida).
% Método: tomaremos el problema como transformar Zl -> Zt mediante (serie X then shunt B),
% resolviendo las dos ecuaciones reales e imaginarias.

% Función auxiliar: calcular Zin resultante para topología serie->shunt:
Z_series_shunt = @(Xseries, Bshunt) ...
    1./(  Bshunt + 1./( Zl + 1j*Xseries ) );  % adm entrada = B + 1/(Zl+jXs) -> Zin = 1/Y

% Queremos Zin == Zt -> dos ecuaciones (real e imag) para las dos incógnitas Xseries,Bshunt.
funA = @(x) [ real(Z_series_shunt(x(1), x(2)) - Zt);
               imag(Z_series_shunt(x(1), x(2)) - Zt) ];

% intentar resolver con fsolve (varios inits)
opts_fsolve = optimoptions('fsolve','Display','off','TolFun',1e-12,'TolX',1e-12);
solvedA = false;
init_guesses = [ 0, 0; 10, 0.01; -10, -0.01; 100, 1; -100, -1 ];
for k=1:size(init_guesses,1)
    try
        x0 = init_guesses(k,:);
        xsol = fsolve(funA, x0, opts_fsolve);
        ZinA = Z_series_shunt(xsol(1), xsol(2));
        if norm([real(ZinA)-real(Zt); imag(ZinA)-imag(Zt)]) < opts.tol
            % aceptamos solución
            result.RedA.topology = 'series->shunt (series X then shunt B at load)';
            result.RedA.Xseries = xsol(1);
            result.RedA.Bshunt = xsol(2);
            result.RedA.Zin_check = ZinA;
            solvedA = true;
            break;
        end
    catch
        % ignora
    end
end

% intentar topología invertida: shunt -> series (shunt en el lado de carga primero)
% Para shunt->series modelamos la carga con una susceptancia shunt en paralelo primero:
Z_shunt_series = @(Xseries, Bshunt) ...
    ( Zl * (1./(1j*Bshunt)) ) ./ ( Zl + (1./(1j*Bshunt)) ) + 1j*Xseries;
% pero más directamente: adm total = 1/(Zl) + Bshunt -> Zpar = 1/(1/Zl + Bshunt); then + jXseries
funA2 = @(x) realimag_wrapper( @(Xs,Bp) ...
    ( 1./( 1./Zl + Bp ) + 1j*Xs ), x, Zt );

if ~solvedA
    for k=1:size(init_guesses,1)
        try
            x0 = init_guesses(k,:);
            xsol = fsolve(@(x) funA2(x), x0, opts_fsolve);
            ZinA = 1./( 1./Zl + xsol(2) ) + 1j*xsol(1);
            if norm([real(ZinA)-real(Zt); imag(ZinA)-imag(Zt)]) < opts.tol
                result.RedA.topology = 'shunt->series (shunt B at load then series X)';
                result.RedA.Xseries = xsol(1);
                result.RedA.Bshunt = xsol(2);
                result.RedA.Zin_check = ZinA;
                solvedA = true;
                break;
            end
        catch
        end
    end
end

if ~solvedA
    result.RedA = struct('message','No se encontró solución L-network con 2 elementos reactivos (revisa condiciones).');
else
    % calcular potencias / comprobar que elementos son puros reactivos
    % Identificar si X positive -> inductancia, negative -> capac
    result.RedA.X_type = ternary(result.RedA.Xseries>0,'L','C');
    result.RedA.B_type = ternary(real(result.RedA.Bshunt)==0 & imag(result.RedA.Bshunt)~=0, ...
                                'reactive suscep', 'complex?');
end

% ------------------ RED B: Elementos distribuidos (single-stub, Z0=50) ----
% Topología: (Z_L) --- series TL length d (Z0) --- punto donde está el stub a tierra (shorted stub) de longitud l.
% Variables a resolver: d (m) y l (m). Condición: la impedancia de entrada vista desde la izquierda
% después de añadir el stub debe ser Zt.
% Fórmulas:
%  Z_trans(d) = Z0 * (Zl + j Z0 tan(beta d)) / (Z0 + j Zl tan(beta d))
%  Y_total = 1./Z_trans + Ystub
%  Ystub_short(l) = 1j*(1/Z0) * tan(beta * l)   (short-circuited stub input admittance)
%  queremos Zin = 1./Y_total == Zt

Ystub_short = @(l) 1j*(1/Z0)*tan(beta*l);
Z_trans = @(d) Z0 .* ( Zl + 1j*Z0.*tan(beta.*d) ) ./ ( Z0 + 1j*Zl.*tan(beta.*d) );

funB = @(x) complex_to_real_imag( @(xx) 1./( 1./( Z_trans(xx(1)) ) + Ystub_short(xx(2)) ) - Zt, x );

% resolver con fsolve (variables en el rango 0..lambda)
lambda = c / f;
initsB = [lambda/20, lambda/20; lambda/10, lambda/10; lambda/4, lambda/8];
solvedB = false;
for k=1:size(initsB,1)
    try
        x0 = initsB(k,:);
        xsol = fsolve(@(x) funB(x), x0, opts_fsolve);
        ZinB = 1./( 1./( Z_trans(xsol(1)) ) + Ystub_short(xsol(2)) );
        if norm([real(ZinB)-real(Zt); imag(ZinB)-imag(Zt)]) < 1e-3
            result.RedB.d = mod(xsol(1), lambda);  % longitud en m (normalizada a lambda)
            result.RedB.l_stub = mod(xsol(2), lambda);
            result.RedB.stub_type = 'short-circuited';
            result.RedB.Zin_check = ZinB;
            solvedB = true;
            break;
        end
    catch
    end
end

if ~solvedB
    % Intentar con open-circuited stub (Ystub_open = -1j*(1/Z0)*cot(beta*l))
    Ystub_open = @(l) -1j*(1/Z0).*cot(beta.*l);
    funBopen = @(x) complex_to_real_imag( @(xx) 1./( 1./( Z_trans(xx(1)) ) + Ystub_open(xx(2)) ) - Zt, x );
    for k=1:size(initsB,1)
        try
            x0 = initsB(k,:);
            xsol = fsolve(@(x) funBopen(x), x0, opts_fsolve);
            ZinB = 1./( 1./( Z_trans(xsol(1)) ) + Ystub_open(xsol(2)) );
            if norm([real(ZinB)-real(Zt); imag(ZinB)-imag(Zt)]) < 1e-3
                result.RedB.d = mod(xsol(1), lambda);
                result.RedB.l_stub = mod(xsol(2), lambda);
                result.RedB.stub_type = 'open-circuited';
                result.RedB.Zin_check = ZinB;
                solvedB = true;
                break;
            end
        catch
        end
    end
end

if ~solvedB
    result.RedB = struct('message','No se encontró solución single-stub con Z0=50 en la frecuencia dada.');
end

% ------------------ verificaciones adicionales y outputs ----------------
% Calcular Zout: impedancia vista desde carga hacia la derecha (útil si queremos comprobar Zout=Zl'?)
% Aquí Zout no es particularmente distinto (red es bilateral ideal); sin embargo calculamos
% la impedancia vista desde el puerto derecho hacia la izquierda para la RedA y RedB.

% Para RedA: calcular Zout (impedancia vista desde la derecha del adaptador hacia la izquierda)
if isfield(result,'RedA') && ~ischar(result.RedA(1))
    try
        if contains(result.RedA.topology,'series->shunt')
            % de la carga hacia la izquierda: serie X en serie con carga, y shunt B a tierra hacia la derecha
            % para Zout (visto desde carga hacia la izquierda) calculamos la impedancia de la red poniendo la fuente a la derecha
            % Sin ambigüedad, devolvemos la impedancia que la red presenta cuando se observa desde el lado de carga:
            % la red es simétrica en perdida? Para consistencia calculamos Zin visto desde la izquierda (ya hecho)
            result.RedA.Zout_check = []; % no crítico en L-network simple
        else
            result.RedA.Zout_check = [];
        end
    catch
    end
end

% Diagnóstico final
result.diagnostics = {};
if solvedA
    resA_err = norm([real(result.RedA.Zin_check)-real(Zt); imag(result.RedA.Zin_check)-imag(Zt)]);
    result.diagnostics{end+1} = sprintf('RedA residual = %.3e', resA_err);
else
    result.diagnostics{end+1} = 'RedA: no solucion encontrada';
end
if solvedB
    resB_err = norm([real(result.RedB.Zin_check)-real(Zt); imag(result.RedB.Zin_check)-imag(Zt)]);
    result.diagnostics{end+1} = sprintf('RedB residual = %.3e', resB_err);
else
    result.diagnostics{end+1} = 'RedB: no solucion encontrada';
end

% Casos particulares Zs==Z0 o Zl==Z0
if abs(Zs - Z0) < 1e-12
    result.diagnostics{end+1} = 'Caso particular detectado: Zs == Z0';
end
if abs(Zl - Z0) < 1e-12
    result.diagnostics{end+1} = 'Caso particular detectado: Zl == Z0';
end

% Graficar si se requiere: comportamiento de Zin(omega) cercano a f
if opts.plot
    freqs = linspace(0.5*f,1.5*f,501);
    ZinA_vec = nan(size(freqs));
    ZinB_vec = nan(size(freqs));
    for ii=1:length(freqs)
        betai = 2*pi*freqs(ii)/c;
        % RedA: simple evaluación en la freq variable (necesitamos recomputar con beta? RedA no depende de beta)
        if solvedA
            ZinA_vec(ii) = Z_series_shunt(result.RedA.Xseries, result.RedA.Bshunt);
        end
        % RedB recomputar using new beta
        if solvedB
            bi = 2*pi*freqs(ii)/c;
            Ztrans_i = Z0 .* ( Zl + 1j*Z0.*tan(bi.*result.RedB.d) ) ./ ( Z0 + 1j*Zl.*tan(bi.*result.RedB.d) );
            if strcmp(result.RedB.stub_type,'short-circuited')
                Ystub_i = 1j*(1/Z0)*tan(bi*result.RedB.l_stub);
            else
                Ystub_i = -1j*(1/Z0)*cot(bi*result.RedB.l_stub);
            end
            ZinB_vec(ii) = 1./( 1./Ztrans_i + Ystub_i );
        end
    end

    figure;
    subplot(2,1,1);
    if solvedA
        plot(freqs, real(ZinA_vec),'LineWidth',1.2); hold on;
        plot(freqs, imag(ZinA_vec),'--','LineWidth',1.2);
        yline(real(Zt),'k:'); yline(imag(Zt),'k:');
        title('Red A: Zin(f) (real y imag)'); xlabel('f (Hz)'); legend('Re Zin','Im Zin');
    else
        text(0.1,0.5,'No hay solución Red A para graficar');
    end
    subplot(2,1,2);
    if solvedB
        plot(freqs, real(ZinB_vec),'LineWidth',1.2); hold on;
        plot(freqs, imag(ZinB_vec),'--','LineWidth',1.2);
        yline(real(Zt),'k:'); yline(imag(Zt),'k:');
        title('Red B: Zin(f) (real y imag)'); xlabel('f (Hz)'); legend('Re Zin','Im Zin');
    else
        text(0.1,0.5,'No hay solucion Red B para graficar');
    end
end

end

% ------------------ funciones auxiliares -----------------------
function out = realimag_wrapper(fun, x, Zt)
    % devuelve vector [Re(f)-Re(Zt); Im(f)-Im(Zt)]
    val = fun(x(1), x(2));
    out = [real(val)-real(Zt); imag(val)-imag(Zt)];
end

function out = complex_to_real_imag(fun, x)
    % fun recibe vector x y devuelve numero complejo: retornamos dos reals
    val = fun(x);
    out = [real(val); imag(val)];
end

function y = ternary(cond, a, b)
    if cond, y = a; else y = b; end
end
