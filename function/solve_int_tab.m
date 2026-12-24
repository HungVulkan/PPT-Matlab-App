function res = solve_int_tab(mode, funcStr, xStr, yStr, a, b, N, method)
    mode   = char(strtrim(string(mode)));
    method = char(strtrim(string(method)));
    bounds = [double(a), double(b)];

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
        N_out = N;
    elseif strcmp(mode, 'Dữ liệu x,y') || strcmp(mode, 'Dữ liệu x, y')
        mode = 'Dữ liệu x, y';
        xa   = parse_vector(xStr, 'x');
        ya   = parse_vector(yStr, 'y');
        fx   = [];
        arg1 = xa;
        arg2 = ya;
        N_out = max(numel(xa) - 1, 0);
    else
        error('Chế độ dữ liệu đầu vào không hợp lệ.');
    end

    switch method
        case 'Hình thang'
            [I, h] = tichphan_hinhthang(mode, arg1, arg2, bounds, N);
        case 'Simpson 1/3'
            [I, h] = tichphan_simpson13(mode, arg1, arg2, bounds, N);
        case 'Simpson 3/8'
            [I, h] = tichphan_simpson38(mode, arg1, arg2, bounds, N);
        otherwise
            error('Phương pháp tích phân không hợp lệ.');
    end

    res = struct( ...
        'mode', mode, ...
        'method', method, ...
        'fx', fx, ...
        'x', xa, ...
        'y', ya, ...
        'bounds', bounds, ...
        'N', N_out, ...
        'I', double(I), ...
        'h', double(h) ...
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

function validate_bounds_and_N(bounds, N, minN, stepN, label)
    if numel(bounds) ~= 2 || any(~isfinite(bounds))
        error('Cận tích phân không hợp lệ.');
    end
    a = bounds(1); b = bounds(2);
    if a >= b
        error('Cận tích phân không hợp lệ: cần a < b.');
    end
    if ~isscalar(N) || ~isfinite(N) || N < minN || floor(N) ~= N
        error('%s yêu cầu số đoạn chia N là số nguyên >= %d.', label, minN);
    end
    if stepN > 1 && mod(N, stepN) ~= 0
        error('%s yêu cầu số đoạn chia N chia hết cho %d.', label, stepN);
    end
end

function [xa, ya, h] = validate_xy_data(arg1, arg2, minPts, stepN, label, requireUniform)
    xa = arg1(:)';
    ya = arg2(:)';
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

    dx = diff(xa);
    if any(dx <= 0)
        error('Các giá trị x phải tăng dần nghiêm ngặt.');
    end

    N = numel(xa) - 1;
    if stepN > 1 && mod(N, stepN) ~= 0
        error('%s yêu cầu số đoạn chia (numel(x) - 1) chia hết cho %d.', label, stepN);
    end

    if requireUniform
        tol = 1e-6 * max(1, max(abs(dx)));
        if max(abs(dx - dx(1))) > tol
            error('%s yêu cầu các mốc x cách đều nhau.', label);
        end
        h = dx(1);
    else
        h = mean(dx);
    end
end

function yy = eval_fx_grid(fx, xx)
    yy = fx(xx);
    if isscalar(yy)
        yy = yy * ones(size(xx));
    end
    yy = yy(:)';
    if numel(yy) ~= numel(xx) || any(~isfinite(yy))
        error('Hàm f(x) trả về giá trị không hợp lệ hoặc sai kích thước trên lưới.');
    end
end

function [I, h] = tichphan_hinhthang(mode, arg1, arg2, bounds, N)
    if strcmp(mode, 'Hàm số')
        validate_bounds_and_N(bounds, N, 1, 1, 'Hình thang');
        h  = (bounds(2) - bounds(1)) / N;
        xx = linspace(bounds(1), bounds(2), N + 1);
        yy = eval_fx_grid(arg1, xx);
        I  = (h / 2) * (yy(1) + 2 * sum(yy(2:end-1)) + yy(end));
    else
        [xa, ya, h] = validate_xy_data(arg1, arg2, 2, 1, 'Hình thang', false);
        dx = diff(xa);
        I  = sum(dx .* (ya(1:end-1) + ya(2:end)) / 2);
    end
end

function [I, h] = tichphan_simpson13(mode, arg1, arg2, bounds, N)
    if strcmp(mode, 'Hàm số')
        validate_bounds_and_N(bounds, N, 2, 2, 'Simpson 1/3');
        h  = (bounds(2) - bounds(1)) / N;
        xx = linspace(bounds(1), bounds(2), N + 1);
        yy = eval_fx_grid(arg1, xx);
    else
        [xa, ya, h] = validate_xy_data(arg1, arg2, 3, 2, 'Simpson 1/3', true);
        yy = ya;
    end
    I = (h / 3) * (yy(1) + 4 * sum(yy(2:2:end-1)) + 2 * sum(yy(3:2:end-2)) + yy(end));
end

function [I, h] = tichphan_simpson38(mode, arg1, arg2, bounds, N)
    if strcmp(mode, 'Hàm số')
        validate_bounds_and_N(bounds, N, 3, 3, 'Simpson 3/8');
        h  = (bounds(2) - bounds(1)) / N;
        xx = linspace(bounds(1), bounds(2), N + 1);
        yy = eval_fx_grid(arg1, xx);
    else
        [xa, ya, h] = validate_xy_data(arg1, arg2, 4, 3, 'Simpson 3/8', true);
        yy = ya;
    end

    N_pts = numel(yy) - 1;
    idx = 2:N_pts;
    sum_mult3 = sum(yy(idx(mod(idx - 1, 3) == 0)));
    sum_other = sum(yy(idx(mod(idx - 1, 3) ~= 0)));
    I = (3 * h / 8) * (yy(1) + 3 * sum_other + 2 * sum_mult3 + yy(end));
end