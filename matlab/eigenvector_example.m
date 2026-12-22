function eigenvector_example()

C = 2*rand(1000,2) - ones(1000,2); 

LC = sqrt(diag(C*C'))*[1 1]; 

C = C./LC;

plot(C(:,1),C(:,2),'.');

hold on;

C = C';

A = [2 .6; .8 2.5];

AC = A*C;

AC = AC';

plot(AC(:,1),AC(:,2),'.');

set(gca,'DataAspectRatio',[1 1 1]); 

hold on;

plot([0 A(1,1)],[0, A(2,1)]);

hold on;

plot([0 A(1,2)],[0, A(2,2)]);

hold on;

[V,D]=eig(A);

plot([0 V(1,1)],[0 V(2,1)]);

hold on; 

plot([0 V(1,2)],[0 V(2,2)]);




