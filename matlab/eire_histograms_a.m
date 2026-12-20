%PLOTS

%BETA ON PALE

hist_ts(BETA_a(2,:),20);

title('ESTIMATED BETA ON "PALE" VALUES (True = 1.55)','Fontsize',12, 'FontWeight', 'bold')

pause;

close all;

%RHO

hist_ts(RHO_a,20);

title('ESTIMATED RHO VALUES (True = .788)','Fontsize',12, 'FontWeight', 'bold')

pause;

close all;

%TRUE PSEUDO R-SQUARE VALUES

hist_ts(Ps_R2_true_a,20);

title('TRUE PSEUDO R-SQUARE VALUES','Fontsize',12, 'FontWeight', 'bold')

pause;

close all;

%ESTIMATED PSEUDO R-SQUARE VALUES

hist_ts(Ps_R2_a,20);

title('ESTIMATED PSEUDO R-SQUARE VALUES','Fontsize',12, 'FontWeight', 'bold')

pause;

close all;

%TRUE OLS R-SQUARE VALUES

hist_ts(Ps_R2_true_a,20);

title('TRUE OLS R-SQUARE VALUES','Fontsize',12, 'FontWeight', 'bold')

pause;

close all;

%ESTIMATED OLS R-SQUARE VALUES

hist_ts(Ps_R2_a,20);

title('ESTIMATED OLS R-SQUARE VALUES','Fontsize',12, 'FontWeight', 'bold')

pause;

close all;

%TRUE SQUARED-CORRELATION VALUES

hist_ts(Cor_true,20);

title('TRUE SQUARED-CORRELATION VALUES','Fontsize',12, 'FontWeight', 'bold')

pause;

close all;

%ESTIMATED SQUARED-CORRELATION VALUES

hist_ts(Cor,20);

title('ESTIMATED SQUARED-CORRELATION VALUES','Fontsize',12, 'FontWeight', 'bold')

pause;

close all;

