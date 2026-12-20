%PLOTS

%BETA ON PALE

hist_ts(BETA(2,:),20);

title('ESTIMATED BETA ON "PALE" VALUES (True = 1.55)','Fontsize',12, 'FontWeight', 'bold')

pause;

close all;

%RHO

hist_ts(RHO,20);

title('ESTIMATED RHO VALUES (True = .788)','Fontsize',12, 'FontWeight', 'bold')

pause;

close all;

%TRUE PSEUDO R-SQUARE VALUES

hist_ts(Ps_R2_true,20);

title('TRUE PSEUDO R-SQUARE VALUES','Fontsize',12, 'FontWeight', 'bold')

pause;

close all;

%ESTIMATED PSEUDO R-SQUARE VALUES

hist_ts(Ps_R2,20);

title('ESTIMATED PSEUDO R-SQUARE VALUES','Fontsize',12, 'FontWeight', 'bold')

pause;

close all;

%TRUE OLS R-SQUARE VALUES

hist_ts(Ps_R2_true,20);

title('TRUE OLS R-SQUARE VALUES','Fontsize',12, 'FontWeight', 'bold')

pause;

close all;

%ESTIMATED OLS R-SQUARE VALUES

hist_ts(Ps_R2,20);

title('ESTIMATED OLS R-SQUARE VALUES','Fontsize',12, 'FontWeight', 'bold')

pause;

close all;
