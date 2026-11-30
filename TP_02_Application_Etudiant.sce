// Executer depuis le dossier contenant les deux fichiers Scilab.
clear; clc;
// Le script retrouve ses fichiers meme si le dossier courant est different.
chdir(get_absolute_file_path("TP_02_Application_Etudiant.sce"));
exec("TP_02_Outils_EDO.sci",-1);

function z=f_test(t,y)
    z=1;
endfunction
[t,y,c]=integrer_edo(f_test,0,1,2,10,"euler");
if max(abs(y-(2+t)))>1d-12 then error("Test constant echoue"); end
mprintf("Test constant Euler : OK, cout=%d\n",c);
meth_ctrl = ["euler","heun","rk4"]; coef_cout = [1 2 4];
for i = 1:3
    [tl, yl, cl] = integrer_edo(f_test, 0, 1, 2, 10, meth_ctrl(i));
    if tl(1)<>0 | abs(tl($)-1)>1d-12 then error("t0/tN incorrects : " + meth_ctrl(i)); end
    if size(tl,"*")<>11 then error("Longueur N+1 incorrecte : " + meth_ctrl(i)); end
    if cl<>coef_cout(i)*10 then error("Cout incorrect : " + meth_ctrl(i)); 
end
end
mprintf("Controles Q2 (t0, tN, longueur, couts) : OK\n");
function z=f_q1(t,y), z=-2*y; endfunction
function z=f_time(t,y), z=t; endfunction
for m_ctrl = ["euler", "heun", "rk4"]
    [t1, y1, c1] = integrer_edo(f_q1, 0, 0.1, 1, 1, m_ctrl);
    mprintf("Q1 %-5s : y1 = %.12f (ref=%.12f), cout=%d\n", m_ctrl, y1($), exp(-0.2), c1);
    [tl, yl, cl] = integrer_edo(f_test, 0, 1, 2, 10, m_ctrl);
    if max(abs(yl - (2 + tl))) > 1d-12 then error("Test affine echoue: " + m_ctrl); end
    [tt, yt, ct] = integrer_edo(f_time, 0, 0.2, 0, 1, m_ctrl);
    mprintf("Q2 temps %-5s : y1 = %.6f\n", m_ctrl, yt($));
end
function z=f_decay(t,y)
    z=-15*y;
endfunction
Ns=[5 10 20 40 80 160];
methodes=["euler", "heun", "rk4"]; // TODO : ajouter "heun" et "rk4" une fois completes.
resultats=[]; // methode_id : 1=euler, 2=heun, 3=rk4 (ordre fixe).
// Conserver cet ordre en ajoutant les methodes.
csvWrite([1;2;3],"TP2_methodes.csv",";",".","%d", ..
    "methode_id (1=euler, 2=heun, 3=rk4)");
for m=1:size(methodes,"*")
    E=zeros(1,size(Ns,"*")); cout=E;
    for j=1:size(Ns,"*")
        [t,y,c]=integrer_edo(f_decay,0,1,1,Ns(j),methodes(m));
        E(j) = max(abs(y - exp(-15 * t)));
        cout(j)=c;
    end
    for j=1:size(Ns,"*")
        p=%nan;
        if j<size(Ns,"*") then p=ordre_edo(E(j),E(j+1)); end
        resultats=[resultats; m Ns(j) 1/Ns(j) E(j) cout(j) p];
    end
end
csvWrite(resultats,"TP2_convergence.csv",";",".","%.12e", ..
    "methode_id;N;h;Emax;nfev;p_vers_ligne_suivante");
disp(resultats);
// Des NaN dans Emax signalent TODO A non termine.
// TODO B : tableau a budget egal (Euler 400, Heun 200, RK4 100 pas).
// TODO C : trajectoires et erreurs ; exclure NaN/zeros du trace log.
// CSV final : ajouter diagnostic le/inle et ordre interpretable.
// Derniere ligne de chaque methode : p=NaN est normal (pas de suivant).

// Application thermique : un modele pedagogique, pas des mesures.
Cth=1000; H=10; P=100; Ta=20; theta0=20;
function z=f_therm(t,theta)
    z=(P-H*(theta-Ta))/Cth;
endfunction
function theta=theta_ref(t,Hval)
    eq=Ta+P/Hval;
    theta=eq+(theta0-eq)*exp(-Hval*t/Cth);
endfunction
diag_lignes = ["methode_id;N;h;Emax;nfev;p_vers_ligne_suivante;stabilite;interpretable"];
for idx_r = 1:size(resultats, 1)
    mid = resultats(idx_r, 1); Nv = resultats(idx_r, 2); hv = resultats(idx_r, 3);
    Ev = resultats(idx_r, 4); cv = resultats(idx_r, 5); pv = resultats(idx_r, 6);
    zv = -15 * hv; stab = "stable";
    if (mid==1 & abs(1+zv)>=1) | (mid==2 & abs(1+zv+zv^2/2)>=1) | ..
       (mid==3 & abs(1+zv+zv^2/2+zv^3/6+zv^4/24)>=1) then stab = "instable"; end
    interp = "oui";
    if stab == "instable" | isnan(pv) then interp = "non"; end
    diag_lignes($+1) = msprintf("%d;%d;%.6f;%.12e;%d;%.6f;%s;%s", mid, Nv, hv, Ev, cv, pv, stab, interp);
end
mputl(diag_lignes, "TP2_convergence.csv");
N_budget = [400, 200, 100];
mprintf("\n--- Comparaison a cout egal : 400 nfev (Q5) ---\n");
for m = 1:3
    [t, y, c] = integrer_edo(f_decay, 0, 1, 1, N_budget(m), methodes(m));
    Eb = max(abs(y - exp(-15 * t)));
    mprintf("%-5s (N=%3d, h=%.4f) : Emax = %.6e, nfev = %d\n", methodes(m), N_budget(m), 1/N_budget(m), Eb, c);
end
scf(0); clf();
couleurs = [2, 3, 5];
for m = 1:3
    idx = find(resultats(:, 1) == m & resultats(:, 4) > 0);
    plot2d(resultats(idx, 3), resultats(idx, 4), style=couleurs(m), logflag="ll");
    e = gce(); e.children(1).mark_style = m; e.children(1).mark_size = 6;
end
xtitle("Convergence sur y'' = -15y (t in [0,1])", "Pas h (adimensionne)", "Erreur maximale E_N");
legend(["Euler (ordre 1)", "Heun (ordre 2)", "RK4 (ordre 4)"], 4);
xs2png(0, "fig1_convergence.png");
scf(1); clf();
t_ex = linspace(0, 1, 200);
plot2d(t_ex, exp(-15 * t_ex), style=1);
couleurs_st = matrix([2, 3, 5], 1, 3);
for m = 1:3
    [ts, ys, cs] = integrer_edo(f_decay, 0, 1, 1, 5, methodes(m));
    plot2d(ts, ys, style=couleurs_st(m));
end
xtitle("Trajectoires sur y'' = -15y pour h = 0.2 (z = -3)", "Temps t (adimensionne)", "Solution y(t)");
legend(["Exacte exp(-15t)", "Euler (instable, R=-2)", "Heun (instable, R=2.5)", "RK4 (instable, R=1.375)"], 2);
xs2png(1, "fig2_stabilite.png");
// TODO D : Application thermique sur [0, 1000] s (Q8-Q9)
mprintf("\n--- Application thermique (Q9) ---\n");
therm_lignes = ["methode_id;methode;N;h_s;z;Emax_degC;nfev;stabilite;critere_01degC"];
for N_th = [100, 10, 4]
    h_th = 1000 / N_th;
    z_th = -H * h_th / Cth;
    for m = 1:3
        [t, th, c] = integrer_edo(f_therm, 0, 1000, theta0, N_th, methodes(m));
        Eth = max(abs(th - theta_ref(t, H)));
        stab_th = "stable";
        R_th = [1+z_th, 1+z_th+z_th^2/2, 1+z_th+z_th^2/2+z_th^3/6+z_th^4/24];
        if abs(R_th(m)) >= 1 then stab_th = "instable"; end
        ok_crit = "non";
        if Eth <= 0.1 & stab_th == "stable" then ok_crit = "oui"; end
        mprintf("N=%3d (h=%5.1f s, z=%5.2f) %-5s : Emax = %.6e C, nfev = %d [%s]\n", N_th, h_th, z_th, methodes(m), Eth, c, ok_crit);
        therm_lignes($+1) = msprintf("%d;%s;%d;%.1f;%.2f;%.12e;%d;%s;%s", m, methodes(m), N_th, h_th, z_th, Eth, c, stab_th, ok_crit);
    end
end
mputl(therm_lignes, "TP2_thermique.csv");
scf(2); clf();
t_th_ex = linspace(0, 1000, 300);
plot2d(t_th_ex, theta_ref(t_th_ex, H), style=1);
for m = 1:3
    [tt, tht, ct] = integrer_edo(f_therm, 0, 1000, theta0, 4, methodes(m));
    plot2d(tt, tht, style=couleurs_st(m));
end
xtitle("Echauffement thermique pour N = 4 (h = 250 s, z = -2.5)", "Temps t (s)", "Temperature theta (deg C)");
legend(["Reference (H=10 W/K)", "Euler (instable, R=-1.5)", "Heun (instable, R=1.625)", "RK4 (stable, R=0.648)"], 4);
xs2png(2, "fig3_thermique.png");
// TODO E : Sensibilite au parametre H (Q10)
ts_sens = matrix([0, 100, 500, 1000], 1, 4);
ref10 = theta_ref(ts_sens, 10);
mprintf("\n--- Sensibilite a H (Q10) ---\n");
for Hval = [8, 12]
    ecarts = theta_ref(ts_sens, Hval) - ref10;
    mprintf("H = %2d W/K : ecarts signes = [%.4f ; %.4f ; %.4f ; %.4f] deg C\n", Hval, ecarts(1), ecarts(2), ecarts(3), ecarts(4));
    mprintf("max |ecart| = %.4f deg C\n", max(abs(ecarts)));
end
scf(3); clf();
plot2d(t_th_ex, theta_ref(t_th_ex, 8), style=2);
plot2d(t_th_ex, theta_ref(t_th_ex, 10), style=1);
plot2d(t_th_ex, theta_ref(t_th_ex, 12), style=5);
xtitle("Sensibilite du modele thermique au coefficient H", "Temps t (s)", "Temperature theta (deg C)");
legend(["H = 8 W/K (theta_inf = 32.5 C)", "H = 10 W/K (theta_inf = 30.0 C)", "H = 12 W/K (theta_inf = 28.3 C)"], 4);
xs2png(3, "fig4_sensibilite_H.png");
