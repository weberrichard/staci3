clear;

network_name = 'balf_mat_year_simp';

% cost_rel,of_p1,of_p2,pref,diam[i]
d1 = importdata(network_name+"_of_p1_log.txt");
d2 = importdata(network_name+"_of_p2_log.txt");

cost_1 = d1(:,1);
of_p1_1 = d1(:,2);
of_p2_1 = d1(:,3);

cost_2 = d2(:,1);
of_p1_2 = d2(:,2);
of_p2_2 = d2(:,3);

% figure;
% plot(cost_1,of_p1_1,'x');
% hold on; grid on;
% plot(cost_2,of_p1_2,'o');
% legend(["Classic","Backup"]);
% xlabel("Relative Cost [-]");
% ylabel("Objective Function 1 [-]");
% 
% figure;
% plot(cost_1,of_p2_1,'x');
% hold on; grid on;
% plot(cost_2,of_p2_2,'o');
% legend(["Classic","Backup"]);
% xlabel("Relative Cost [-]");
% ylabel("Objective Function 1 [-]");

% loading pareto fronts
pf1 = importdata(network_name+"_of_p1_pareto.txt");
pf2 = importdata(network_name+"_of_p2_pareto.txt");

% searching all data for the pf
idx1 = logical(ismember(cost_1,pf1(:,1)).*ismember(of_p1_1,pf1(:,2)));
idx2 = logical(ismember(cost_2,pf2(:,1)).*ismember(of_p2_2,pf2(:,2)));

pf1_all = d1(idx1,:);
pf2_all = d2(idx2,:);

figure;
plot(pf1_all(:,1),pf1_all(:,2),'x');
hold on; grid on;
plot(pf2_all(:,1),pf2_all(:,2),'o');
xlabel("Relative Cost [-]");
ylabel("Objective Function 1 [-]");
legend(["Classic","Backup"]);

figure;
plot(pf1_all(:,1),pf1_all(:,3),'x');
hold on; grid on;
plot(pf2_all(:,1),pf2_all(:,3),'o');
xlabel("Relative Cost [-]");
ylabel("Objective Function 2 [-]");
legend(["Classic","Backup"]);
