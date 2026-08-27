%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% 函数说明
%参数：K信息位个数，N码长
%功能：输入信息位和码长，获取5GNR标准下的校验矩阵
%输出：输出校验矩阵H、校验基矩阵H_base、扩展因子Z、校验矩阵行M、校验矩阵列N
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% 协议说明
%基矩阵有两类 
% BG1 46*68 支持码率范围{1/3，2/5，1/2，2/3，3/4，5/6，8/9}，支持最大信息bit 8448
% BG2 42*52，所支持的码率范围{1/5，1/3，2/5，1/2，2/3}。支持最大信息bit 3840

%信息位根据码率计算
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function LDPC = NR_H(K,N)
    R = K/N;
    load('BG1.mat');
    load('BG2.mat');
    %% 选择BG1 or BG2
    chose = 0;  %选择BG1 or BG2
    kb = 0;     %选择信息列数
    error = 0;
    if K> 3840 || R>2/3
        chose = 1;
        kb = 22;
    else 
        chose = 2;
            if K > 640
                kb = 10;
            elseif K > 560
                kb = 9;
            elseif K > 192
                kb = 8;
            elseif K <= 192
                kb = 6;
            end
    end

    %% 计算扩展因子，以及确定基图的行和列
    Z = ceil(K/kb);
    Z_tab = [2,4,8,16,32,64,128,256,...  %所有Z值情况
        3,6,12,24,48,96,192,384,...
        5,10,20,40,80,160,320,...
        7,14,28,56,112,224,...
        9,18,36,72,144,288,...
        11,22,44,88,176,352,...
        13,26,52,104,208,...
        15,30,60,120,240];
    set_a = [2,3,5,7,9,11,13,15];
    greater_than_Z = Z_tab(Z_tab >= Z);
    if isempty(greater_than_Z)
        error = 1;
        return;
    else
        Z = min(greater_than_Z);        %得到Z值
    end
    for j = 0:7
        a = Z / 2^j;
        if all(a == round(a) && ismember(a, set_a))
            break;
        end
    end
    if ~ismember(a, set_a)
        return;
    end
    nb = floor(kb/R)+2;
    mb = nb - kb ;
    
    %% 选择最初的基矩阵
    if chose == 1
        switch a
            case 2
                P = BG1.a2;
            case 3
                P = BG1.a3;
            case 5
                P = BG1.a5;
            case 7
                P = BG1.a7;
            case 9
                P = BG1.a9;
            case 11
                P = BG1.a11;
            case 13
                P = BG1.a13;
            case 15
                P = BG1.a15;
        end
    elseif chose == 2
        switch a
            case 2
                P = BG2.a2;
            case 3
                P = BG2.a3;
            case 5
                P = BG2.a5;
            case 7
                P = BG2.a7;
            case 9
                P = BG2.a9;
            case 11
                P = BG2.a11;
            case 13
                P = BG2.a13;
            case 15
                P = BG2.a15;
        end  
    end
    
    %% 根据码率码长截取矩阵
    if chose == 1
        A = P(1:4,1:kb);
        B = P(1:4,23:26);
        C = P(5:mb,1:kb);
        D = P(5:mb,23:26);
        I = eye(mb-4)-1;
    elseif chose == 2
        A = P(1:4,1:kb);
        B = P(1:4,11:14);
        C = P(5:mb,1:kb);
        D = P(5:mb,11:14);
        I = eye(mb-4)-1;
    end

    H_base = [A,B,zeros(4,mb-4)-1;
          C,D,I];
    for i = 1 : size(H_base, 1)
        for j = 1 : size(H_base, 2)
            if H_base(i, j) > 0
                H_base(i, j) = mod(H_base(i, j), Z);
            end
        end
    end

    if error == 0
        H = zeros(Z * mb, Z * nb, 'uint8');
        I_matrix = eye(Z, 'uint8');
        for i = 1 : mb
            for j = 1 : nb
                if H_base(i, j) ~= - 1
                    H((i - 1) * Z + 1 : i * Z, (j - 1) * Z + 1 : j * Z) = circshift(I_matrix, H_base(i, j), 2);
                end
            end
        end
        LDPC.H = double(H);
        LDPC.H_base = H_base ;
        LDPC.Z = Z ;
        LDPC.R = (nb-mb)/nb ;
        LDPC.N = Z * nb ;
        LDPC.K = Z * (nb - mb) ;
    else
        disp("不符合5G NR协议规范");
    end
end



