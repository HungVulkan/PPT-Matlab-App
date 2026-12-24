function res = solve_interp_tab(xStr, yStr, method, xEval)
    xa = parse_vector(xStr, 'x');
    ya = parse_vector(yStr, 'y');

    if ~isscalar(xEval) || ~isfinite(xEval)
        error('Giá trị cần nội suy không hợp lệ.');
    end

    % Sắp xếp theo xa tăng dần để vẽ đường mượt hơn
    [xa, idx] = sort(xa);
    ya = ya(idx);

    switch strtrim(string(method))
        case 'Lagrange'
            [yEval, pSym, pHandle] = noisuy_lagrange(xa, ya, xEval);
        case 'Nội suy Newton'
            [yEval, pSym, pHandle] = noisuy_newton(xa, ya, xEval);
        otherwise
            error('Phương pháp nội suy không hợp lệ.');
    end

    polyStr = char(vpa(pSym, 6));

    res = struct( ...
        'x', xa, ...
        'y', ya, ...
        'polyStr', polyStr, ...
        'pSym', pSym, ...
        'pHandle', pHandle, ...
        'xEval', xEval, ...
        'yEval', double(yEval) ...
    );
end

function v = parse_vector(rawStr, name)
    s = strtrim(string(rawStr));
    if strlength(s) == 0
        error('Dữ liệu %s không được để trống.', name);
    end
    s = erase(s, ["[", "]", "(", ")"]);
    s = replace(s, [";", ","], " ");
    v = str2double(split(strtrim(s)))';
    v = v(~isnan(v));
    if isempty(v) || ~all(isfinite(v))
        error('Dữ liệu %s không hợp lệ. Ví dụ: 0, 1, 2, 3', name);
    end
end

function [y_eval, P_sym, P_func] = noisuy_lagrange(xa, ya, x_eval)
    n = length(xa);
    if n ~= length(ya) || n < 2
        error('Dữ liệu x và y phải có cùng độ dài và ít nhất 2 điểm.');
    end
    if length(unique(xa)) ~= n
        error('Các mốc nội suy x không được trùng nhau.');
    end

    % Dựng đa thức Lagrange dạng Symbolic
    syms x;
    P_sym = sym(0);
    for i = 1:n
        L_i = sym(1);
        for j = 1:n
            if i ~= j
                L_i = L_i * (x - xa(j)) / (xa(i) - xa(j));
            end
        end
        P_sym = P_sym + ya(i) * L_i;
    end

    P_sym = expand(P_sym);
    P_func = matlabFunction(P_sym, 'Vars', x);
    y_eval = P_func(x_eval);
end

function [y_eval, P_sym, P_func] = noisuy_newton(xa, ya, x_eval)
    n = length(xa);
    if n ~= length(ya) || n < 2
        error('Dữ liệu x và y phải có cùng độ dài và ít nhất 2 điểm.');
    end
    if length(unique(xa)) ~= n
        error('Các mốc nội suy x không được trùng nhau.');
    end

    % Tính tỷ sai phân
    d = ya;
    for i = 2:n
        for j = n:-1:i
            d(j) = (d(j) - d(j - 1)) / (xa(j) - xa(j - i + 1));
        end
    end

    % Dựng đa thức Newton dạng Symbolic
    syms x;
    P_sym = sym(d(n));
    for i = n-1:-1:1
        P_sym = P_sym * (x - xa(i)) + d(i);
    end

    P_sym = expand(P_sym);
    P_func = matlabFunction(P_sym, 'Vars', x);
    y_eval = P_func(x_eval);
end