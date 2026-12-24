function res = solve_deriv_tab(mode, funcStr, xStr, yStr, xEval, h, method, order)
    mode   = char(strtrim(string(mode)));
    method = char(strtrim(string(method)));
    order  = char(strtrim(string(order)));
    xEval  = double(xEval);
    h      = double(h);

    if ~isscalar(xEval) || ~isfinite(xEval)
        error('Giá trị x cần tính đạo hàm không hợp lệ.');
    end

    if strcmp(mode, 'Hàm số')
        expr = strtrim(string(funcStr));
        if strlength(expr) == 0
            error('Hàm số f(x) không được để trống.');
        end
        if startsWith(expr, "@")
            expr = normalize_handle_expr(expr);
        else
            expr = "@(x) " + normalize_elementwise_expr(expr);
        end
        fx   = str2func(char(expr));
        arg1 = fx;
        arg2 = [];
        xa   = [];
        ya   = [];
        hOut = h;
    elseif strcmp(mode, 'Dữ liệu x,y') || strcmp(mode, 'Dữ liệu x, y')
        mode = 'Dữ liệu x, y';
        xa   = parse_vector(xStr, 'x');
        ya   = parse_vector(yStr, 'y');
        fx   = [];
        arg1 = xa;
        arg2 = ya;
        hOut = NaN;
    else
        error('Chế độ dữ liệu đầu vào không hợp lệ.');
    end

    switch method
        case 'Tiến'
            [dy, cong_thuc, hUsed] = daoham_tien(mode, arg1, arg2, xEval, h, order);
        case 'Lùi'
            [dy, cong_thuc, hUsed] = daoham_lui(mode, arg1, arg2, xEval, h, order);
        case 'Trung tâm'
            [dy, cong_thuc, hUsed] = daoham_trungtam(mode, arg1, arg2, xEval, h);
        otherwise
            error('Phương pháp đạo hàm không hợp lệ.');
    end

    if strcmp(mode, 'Dữ liệu x, y')
        hOut = hUsed;
    end

    res = struct( ...
        'mode', mode, ...
        'method', method, ...
        'order', order, ...
        'fx', fx, ...
        'x', xa, ...
        'y', ya, ...
        'xEval', xEval, ...
        'h', double(hOut), ...
        'dy', double(dy), ...
        'cong_thuc', cong_thuc ...
    );
end

function expr = normalize_handle_expr(expr)
    s = char(expr);
    idx = strfind(s, ')');
    if ~isempty(idx)
        prefix = string(s(1:idx(1)));
        body   = normalize_elementwise_expr(string(s(idx(1)+1:end)));
        expr   = prefix + body;
    end
end

function body = normalize_elementwise_expr(body)
    body = regexprep(body, '(?<!\.)\^', '.^');
    body = regexprep(body, '(?<!\.)\*', '.*');
    body = regexprep(body, '(?<!\.)/', './');
end

function v = parse_vector(rawStr, name)
    s = strtrim(string(rawStr));
    if strlength(s) == 0
        error('Dữ liệu %s không được để trống.', name);
    end
    if contains(s, ":") && ~contains(s, ["[", "]", ","])
        v = str2num(char(s)); %#ok<ST2NM>
    else
        s = erase(s, ["[", "]", "(", ")"]);
        s = replace(s, [";", ","], " ");
        v = str2double(split(strtrim(s)))';
    end
    if isempty(v) || any(~isfinite(v))
        error('Dữ liệu %s không hợp lệ (chứa NaN/Inf hoặc ký tự sai). Ví dụ: 0:0.1:1 hoặc 0, 0.5, 1', name);
    end
    v = v(:)';
end

function validate_h_func(h)
    if ~isscalar(h) || ~isfinite(h) || h <= 0
        error('Bước nhảy h phải là số dương hữu hạn.');
    end
end

function idx = validate_xy_common(xa, ya, minPts, label, x_eval)
    xa = xa(:)'; ya = ya(:)';
    if isempty(xa) || isempty(ya)
        error('Mảng x và mảng y không được để trống.');
    end
    if any(~isfinite(xa)) || any(~isfinite(ya))
        error('Mảng x và mảng y phải chứa các giá trị hữu hạn.');
    end
    if numel(xa) ~= numel(ya)
        error('Mảng x và mảng y phải có cùng số phần tử (hiện tại %d và %d).', numel(xa), numel(ya));
    end
    if numel(xa) < minPts
        error('%s yêu cầu ít nhất %d điểm dữ liệu.', label, minPts);
    end
    if any(diff(xa) <= 0)
        error('Các giá trị x phải tăng dần nghiêm ngặt.');
    end
    idx = find(abs(xa - x_eval) < 1e-9, 1);
    if isempty(idx)
        error('Giá trị x cần tính đạo hàm phải nằm trong mảng dữ liệu x.');
    end
end

function [dy, cong_thuc, hUsed] = daoham_lui(mode, arg1, arg2, x_eval, h, order)
    if strcmp(mode, 'Hàm số')
        validate_h_func(h);
        fx = arg1;
        if strcmp(order, 'O(h)')
            dy = (fx(x_eval) - fx(x_eval - h)) / h;
            cong_thuc = '[f(x) - f(x - h)] / h';
        else
            dy = (3*fx(x_eval) - 4*fx(x_eval - h) + fx(x_eval - 2*h)) / (2*h);
            cong_thuc = '[3f(x) - 4f(x - h) + f(x - 2h)] / (2h)';
        end
        hUsed = h;
    else
        xa = arg1; ya = arg2;
        idx = validate_xy_common(xa, ya, 2, 'Xấp xỉ lùi', x_eval);
        if idx <= 1
            error('Không đủ điểm bên trái để tính xấp xỉ lùi tại x = %.4f.', x_eval);
        end
        h_local = xa(idx) - xa(idx - 1);
        if strcmp(order, 'O(h)')
            dy = (ya(idx) - ya(idx - 1)) / h_local;
            cong_thuc = '(y_i - y_{i-1}) / h';
        else
            if idx - 2 < 1
                error('Xấp xỉ lùi O(h^2) cần ít nhất 2 điểm bên trái x_i.');
            end
            h_prev = xa(idx - 1) - xa(idx - 2);
            tol = 1e-6 * max(1, max(abs([h_local, h_prev])));
            if abs(h_local - h_prev) > tol
                error('Xấp xỉ lùi O(h^2) yêu cầu các mốc x_i, x_{i-1}, x_{i-2} cách đều nhau.');
            end
            dy = (3*ya(idx) - 4*ya(idx - 1) + ya(idx - 2)) / (2*h_local);
            cong_thuc = '(3y_i - 4y_{i-1} + y_{i-2}) / (2h)';
        end
        hUsed = h_local;
    end
end

function [dy, cong_thuc, hUsed] = daoham_tien(mode, arg1, arg2, x_eval, h, order)
    if strcmp(mode, 'Hàm số')
        validate_h_func(h);
        fx = arg1;
        if strcmp(order, 'O(h)')
            dy = (fx(x_eval + h) - fx(x_eval)) / h;
            cong_thuc = '[f(x + h) - f(x)] / h';
        else
            dy = (-3*fx(x_eval) + 4*fx(x_eval + h) - fx(x_eval + 2*h)) / (2*h);
            cong_thuc = '[-3f(x) + 4f(x + h) - f(x + 2h)] / (2h)';
        end
        hUsed = h;
    else
        xa = arg1; ya = arg2;
        idx = validate_xy_common(xa, ya, 2, 'Xấp xỉ tiến', x_eval);
        if idx >= numel(xa)
            error('Không đủ điểm bên phải để tính xấp xỉ tiến tại x = %.4f.', x_eval);
        end
        h_local = xa(idx + 1) - xa(idx);
        if strcmp(order, 'O(h)')
            dy = (ya(idx + 1) - ya(idx)) / h_local;
            cong_thuc = '(y_{i+1} - y_i) / h';
        else
            if idx + 2 > numel(xa)
                error('Xấp xỉ tiến O(h^2) cần ít nhất 2 điểm bên phải x_i.');
            end
            h_next = xa(idx + 2) - xa(idx + 1);
            tol = 1e-6 * max(1, max(abs([h_local, h_next])));
            if abs(h_local - h_next) > tol
                error('Xấp xỉ tiến O(h^2) yêu cầu các mốc x_i, x_{i+1}, x_{i+2} cách đều nhau.');
            end
            dy = (-3*ya(idx) + 4*ya(idx + 1) - ya(idx + 2)) / (2*h_local);
            cong_thuc = '(-3y_i + 4y_{i+1} - y_{i+2}) / (2h)';
        end
        hUsed = h_local;
    end
end

function [dy, cong_thuc, hUsed] = daoham_trungtam(mode, arg1, arg2, x_eval, h)
    if strcmp(mode, 'Hàm số')
        validate_h_func(h);
        fx = arg1;
        dy = (fx(x_eval + h) - fx(x_eval - h)) / (2*h);
        cong_thuc = '[f(x + h) - f(x - h)] / (2h)';
        hUsed = h;
    else
        xa = arg1; ya = arg2;
        idx = validate_xy_common(xa, ya, 3, 'Xấp xỉ trung tâm', x_eval);
        if idx <= 1 || idx >= numel(xa)
            error('Xấp xỉ trung tâm cần cả điểm bên trái và bên phải x = %.4f.', x_eval);
        end
        h_left  = xa(idx) - xa(idx - 1);
        h_right = xa(idx + 1) - xa(idx);
        tol = 1e-6 * max(1, max(abs([h_left, h_right])));
        if abs(h_left - h_right) > tol
            error('Xấp xỉ trung tâm yêu cầu khoảng cách hai bên x_i bằng nhau.');
        end
        dy = (ya(idx + 1) - ya(idx - 1)) / (h_left + h_right);
        cong_thuc = '(y_{i+1} - y_{i-1}) / (2h)';
        hUsed = 0.5 * (h_left + h_right);
    end
end