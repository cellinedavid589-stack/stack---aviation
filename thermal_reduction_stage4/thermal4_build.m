function m = thermal4_build(p,cells_per_layer,kind)
%THERMAL4_BUILD 同一物理网络的全阶或平均温度三状态模型。
% p为thermal_ref_parameters输出；cells_per_layer为1x7正整数；
% kind='reference'、'mean3'或'ccl4'。输出m含显式状态/输入/观测映射。
% 动态状态为相对348.15 K的温差；输入9x1=[7层总热率W;2侧入口温差K]。
% reference状态为[左板;内部CV;右板]；mean3为[左板;内部平均;右板]。
% ccl4候选为[左板;其余6层平均;右板;CCL平均]，两组热容不重叠。
% 复用阶段3物理组装，不修改物性，不计入冷却水热容。
% 无时间推进、绘图或IO；不支持的kind报错。矩阵失败直接抛出错误。
f = thermal_ref_build(p,cells_per_layer);
N = f.n_state; ii = f.internal; bb = f.plates;
C = f.C_J_K; c = C(ii); Cm = sum(c);
Bphysical = [f.source_map f.cool_map];
if strcmp(kind,'reference')
    R = speye(N); D = sparse(N,9);
    A = -spdiags(1./C,0,N,N)*f.K_W_K;
    B = spdiags(1./C,0,N,N)*Bphysical;
    energy = C;
elseif any(strcmp(kind,{'mean3','ccl4'}))
    % 各储热组采用共同升温率，且重构保持各组热容加权平均。
    if strcmp(kind,'mean3')
        Cgroup = c;
        group_states = 2;
    else
        isCCL = f.layer_id==5;
        Cgroup = [c.*(~isCCL) c.*isCCL];
        group_states = [2 4];
    end
    Csum = sum(Cgroup,1); ng = size(Cgroup,2); nr = ng+2;
    Kii = f.K_W_K(ii,ii);
    H = Kii\[-f.K_W_K(ii,bb) f.source_map(ii,:) Cgroup];
    Hb = H(:,1:2); Hq = H(:,3:9); h = H(:,10:end);
    Wgroup = diag(1./Csum)*Cgroup';
    target_group = zeros(ng,nr); target_group(:,group_states)=eye(ng);
    direct = zeros(numel(ii),nr); direct(:,[1 3])=Hb;
    vz = (Wgroup*h)\(Wgroup*direct-target_group);
    vq = (Wgroup*h)\(Wgroup*Hq);
    R = zeros(N,nr); D = zeros(N,9);
    R(1,1)=1; R(end,3)=1;
    R(ii,:) = direct-h*vz;
    D(ii,1:7) = Hq-h*vq;
    F = boundary_map(f);
    J = F*R; Jinput = F*D;
    G = diag(f.cool_G_W_K);
    A = zeros(nr); B = zeros(nr,9);
    A([1 3],:) = diag(1./C(bb))*(J-G*R(bb,:));
    B([1 3],:) = diag(1./C(bb))*(Jinput+[zeros(2,7) G]);
    A(group_states,:) = vz;
    B(group_states,1:7) = vq;
    energy = zeros(nr,1); energy([1 3])=C(bb); energy(group_states)=Csum;
else
    error('Thermal4:Kind','Use reference, mean3 or ccl4.');
end
% 公共观测顺序：Tm, TCCL, 两板, 两界面热流, 两冷却热流, 两出口。
F = boundary_map(f);
L = sparse(10,N); U = zeros(10,9);
L(1,ii) = c'/Cm;
L(2,ii) = f.layer_mean_weights(:,5)';
L(3,bb(1)) = 1; L(4,bb(2)) = 1;
L(5:6,:) = F;
L(7:8,bb) = diag(f.cool_G_W_K);
U(7:8,8:9) = -diag(f.cool_G_W_K);
L(9:10,:) = diag(1./f.cool_flow_cp_W_K)*L(7:8,:);
U(9:10,8:9) = eye(2)-diag(f.cool_G_W_K./f.cool_flow_cp_W_K);
O = L*R; P = L*D+U;
m = struct('kind',kind,'full',f,'A',A,'B',B,'R',R,'D',D, ...
    'O',O,'P',P,'C_energy_J_K',energy,'n_state',size(A,1),'Tref_K',348.15);
if strcmp(kind,'reference')
    target = O(1,:);
else
    target = zeros(1,size(A,1)); target(group_states)=Csum/Cm;
end
m.mean_constraint_R_error = max(abs(full(c'*R(ii,:)/Cm-target)));
m.mean_constraint_D_error = max(abs(full(c'*D(ii,:)/Cm)));
m.energy_map_R_error = max(abs(full(C'*R-energy')));
m.energy_map_D_error = max(abs(full(C'*D)));
m.Aaug = [sparse(A) sparse(m.n_state,3);sparse(O(7:8,:)) sparse(2,3); ...
    sparse(1,m.n_state+3)];
m.Baug = [B;P(7:8,:);ones(1,7) 0 0];
end

function F = boundary_map(f)
N = f.n_state; g = f.face_G_W_K;
F = sparse([1 1 2 2],[1 2 N-1 N],[-g(1) g(1) g(end) -g(end)],2,N);
end
