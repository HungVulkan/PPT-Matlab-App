function res = solve_reg_tab(xStr, yStr, method, xPred)
    x = parse_vec_reg(xStr, 'x');
    y = parse_vec_reg(yStr, 'y');

    if ~isscalar(xPred) || ~isfinite(xPred)
        error('Giá trị cần dự đoán không hợp lệ.');
    end

    m = strtrim(string(method));
    switch m
        case {'Tuyến tính', 'Hồi quy tuyến tính'}
            [yPred, eqStr, fHandle, r2] = hoiquy_tuyentinh(x, y, xPred);
        case {'Hàm mũ', 'Hồi quy hàm mũ'}
            [yPred, eqStr, fHandle, r2] = hoiquy_hammu(x, y, xPred);
        case {'Hàm mũ e', 'Hồi quy hàm mũ e', 'Hàm mũ cơ số e'}
            [yPred, eqStr, fHandle, r2] = hoiquy_hammue(x, y, xPred);
        case {'Logarit', 'Hồi quy Logarit', 'Hồi quy logarit'}
            [yPred, eqStr, fHandle, r2] = hoiquy_logarit(x, y, xPred);
        otherwise
            error('Phương pháp hồi quy không hợp lệ: %s', m);
    end

    res = struct( ...
        'x', x(:).', ...
        'y', y(:).', ...
        'eqStr', eqStr, ...
        'fHandle', fHandle, ...
        'xPred', double(xPred), ...
        'yPred', double(yPred), ...
        'r2', double(r2) ...
    );
end

function v = parse_vec_reg(rawStr, name)
    s = strtrim(string(rawStr));
    if strlength(s) == 0
        error('Dữ liệu %s không được để trống.', name);
    end
    s = erase(s, ["[", "]", "(", ")"]);
    s = replace(s, [";", ","], " ");
    v = str2double(split(strtrim(s))).';
    v = v(~isnan(v));
    if isempty(v) || ~all(isfinite(v))
        error('Dữ liệu %s không hợp lệ. Ví dụ: 1, 2, 3, 4', name);
    end
end

function [y_pred, eq_str, f_plot, r2] = hoiquy_tuyentinh(x, y, x_pred)
    x = x(:); y = y(:);
    n = length(x);
    if n ~= length(y) || n < 2
        error('Dữ liệu x và y phải có cùng độ dài và ít nhất 2 điểm.');
    end

    xm = mean(x);
    ym = mean(y);
    denom = sum((x - xm).^2);
    if denom == 0
        error('Các giá trị x không được giống hệt nhau.');
    end

    a = sum((x - xm) .* (y - ym)) / denom;
    b = ym - a * xm;

    f_plot = @(t) a .* t + b;
    y_pred = f_plot(x_pred);

    y_hat = f_plot(x);
    ss_tot = sum((y - ym).^2);
    if ss_tot == 0
        r2 = 1;
    else
        r2 = 1 - sum((y - y_hat).^2) / ss_tot;
    end

    if b >= 0
        eq_str = sprintf('y = %.4f*x + %.4f', a, b);
    else
        eq_str = sprintf('y = %.4f*x - %.4f', a, abs(b));
    end
end

function [y_pred, eq_str, f_plot, r2] = hoiquy_hammu(x, y, x_pred)
    x = x(:); y = y(:);
    if length(x) ~= length(y) || length(x) < 2
        error('Dữ liệu x và y phải có cùng độ dài và ít nhất 2 điểm.');
    end
    if any(x <= 0) || any(y <= 0)
        error('Hồi quy hàm mũ y = a*x^b yêu cầu tất cả giá trị x > 0 và y > 0.');
    end

    % Tuyến tính hóa: ln(y) = b*ln(x) + ln(a)
    X = log(x);
    Y = log(y);
    Xm = mean(X);
    Ym = mean(Y);
    denom = sum((X - Xm).^2);
    if denom == 0
        error('Các giá trị x không được giống hệt nhau.');
    end

    b = sum((X - Xm) .* (Y - Ym)) / denom;
    ln_a = Ym - b * Xm;
    a = exp(ln_a);

    f_plot = @(t) a .* (t.^b);
    y_pred = f_plot(x_pred);

    y_hat = f_plot(x);
    ss_tot = sum((y - mean(y)).^2);
    if ss_tot == 0
        r2 = 1;
    else
        r2 = 1 - sum((y - y_hat).^2) / ss_tot;
    end

    eq_str = sprintf('y = %.4f * x^(%.4f)', a, b);
end

function [y_pred, eq_str, f_plot, r2] = hoiquy_hammue(x, y, x_pred)
    x = x(:); y = y(:);
    if length(x) ~= length(y) || length(x) < 2
        error('Dữ liệu x và y phải có cùng độ dài và ít nhất 2 điểm.');
    end
    if any(y <= 0)
        error('Hồi quy hàm mũ e (y = a*e^(bx)) yêu cầu tất cả giá trị y > 0.');
    end

    % Tuyến tính hóa: ln(y) = b*x + ln(a)
    Y = log(y);
    xm = mean(x);
    Ym = mean(Y);
    denom = sum((x - xm).^2);
    if denom == 0
        error('Các giá trị x không được giống hệt nhau.');
    end

    b = sum((x - xm) .* (Y - Ym)) / denom;
    ln_a = Ym - b * xm;
    a = exp(ln_a);

    f_plot = @(t) a .* exp(b .* t);
    y_pred = f_plot(x_pred);

    y_hat = f_plot(x);
    ss_tot = sum((y - mean(y)).^2);
    if ss_tot == 0
        r2 = 1;
    else
        r2 = 1 - sum((y - y_hat).^2) / ss_tot;
    end

    eq_str = sprintf('y = %.4f * e^(%.4f*x)', a, b);
end

function [y_pred, eq_str, f_plot, r2] = hoiquy_logarit(x, y, x_pred)
    x = x(:); y = y(:);
    if length(x) ~= length(y) || length(x) < 2
        error('Dữ liệu x và y phải có cùng độ dài và ít nhất 2 điểm.');
    end
    if any(x <= 0)
        error('Hồi quy Logarit yêu cầu tất cả giá trị x > 0.');
    end

    % Tuyến tính hóa: y = b*ln(x) + a
    X = log(x);
    Xm = mean(X);
    ym = mean(y);
    denom = sum((X - Xm).^2);
    if denom == 0
        error('Các giá trị x không được giống hệt nhau.');
    end

    b = sum((X - Xm) .* (y - ym)) / denom;
    a = ym - b * Xm;

    f_plot = @(t) a + b .* log(t);
    y_pred = f_plot(x_pred);

    y_hat = f_plot(x);
    ss_tot = sum((y - ym).^2);
    if ss_tot == 0
        r2 = 1;
    else
        r2 = 1 - sum((y - y_hat).^2) / ss_tot;
    end

    if b >= 0
        eq_str = sprintf('y = %.4f + %.4f*ln(x)', a, b);
    else
        eq_str = sprintf('y = %.4f - %.4f*ln(x)', a, abs(b));
    end
end