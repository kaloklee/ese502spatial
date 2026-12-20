%PLOTS

%PSEUDO R-SQUARE VALUES

plot(Ps_R2_true,Ps_R2,'k.','MarkerSize',10);

hold on;

plot(Ps_R2,Ps_R2,'r','LineWidth',2);

title('PSEUDO R-SQUARE VALUES','Fontsize',12, 'FontWeight', 'bold')

xlabel('True Pseudo R-Square','Fontsize',12, 'FontWeight', 'bold');

ylabel('Estimated Pseudo R-Square','Fontsize',12, 'FontWeight', 'bold');

pause;

close all;

%OLS R-SQUARE VALUES

plot(OLS_R2_true,OLS_R2,'k.','MarkerSize',10);

hold on;

plot(OLS_R2,OLS_R2,'r','LineWidth',2);

title('OLS R-SQUARE VALUES','Fontsize',12, 'FontWeight', 'bold')

xlabel('True OLS R-Square','Fontsize',12, 'FontWeight', 'bold');

ylabel('Estimated OLS R-Square','Fontsize',12, 'FontWeight', 'bold');

pause;

close all;

%COMPARISON OF TRUE VALUES

plot(OLS_R2_true,Ps_R2_true,'k.','MarkerSize',10);

hold on;

plot(Ps_R2_true,Ps_R2_true,'r','LineWidth',2);

title('COMPARISON OF TRUE VALUES','Fontsize',12, 'FontWeight', 'bold')

xlabel('True OLS R-Square','Fontsize',12, 'FontWeight', 'bold');

ylabel('True Pseudo R-Square','Fontsize',12, 'FontWeight', 'bold');

pause;

close all;

%COMPARISON OF ESTIMATED VALUES

plot(OLS_R2,Ps_R2,'k.','MarkerSize',10);

hold on;

plot(Ps_R2,Ps_R2,'r','LineWidth',2);

title('COMPARISON OF ESTIMATED VALUES','Fontsize',12, 'FontWeight', 'bold')

xlabel('Estimated OLS R-Square','Fontsize',12, 'FontWeight', 'bold');

ylabel('Estimated Pseudo R-Square','Fontsize',12, 'FontWeight', 'bold');

pause;

close all;

%SQUARED_CORRELATION VALUES

plot(Cor_true,Cor,'k.','MarkerSize',10);

hold on;

plot(Cor_true,Cor_true,'r','LineWidth',2);

title('SQUARED-CORRELATION VALUES','Fontsize',12, 'FontWeight', 'bold')

xlabel('True Squared-Correlation','Fontsize',12, 'FontWeight', 'bold');

ylabel('Estimated Squared-Correlation','Fontsize',12, 'FontWeight', 'bold');

pause;

close all;