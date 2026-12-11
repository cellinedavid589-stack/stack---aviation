function m = thermal4_prepare_modal(m)
%THERMAL4_PREPARE_MODAL 为分段常量/半余弦输入预计算线性时间解析映射。
% 输入/输出m为thermal4_build结构；不改物理矩阵。开销须与推进分开记录。
% 全阶使用热容加权对称特征分解，降阶模型使用小矩阵特征分解。
% 特征值非负、非实时报错；本函数不进行时间推进或IO。
if strcmp(m.kind,'reference')
    c = m.full.C_J_K;
    D = spdiags(1./sqrt(c),0,numel(c),numel(c));
    S = full(-D*m.full.K_W_K*D);
    [V,E] = eig((S+S')/2);
    m.modal_V = D*V; m.modal_W = V'*spdiags(sqrt(c),0,numel(c),numel(c));
else
    [V,E] = eig(full(m.A));
    m.modal_V = V; m.modal_W = V\eye(size(V));
end
m.modal_lambda = diag(E);
if ~isreal(m.modal_lambda) || any(m.modal_lambda>=0)
    error('Thermal4:Modes','Expected real strictly decaying thermal modes.');
end
m.modal_B = m.modal_W*m.B;
end
