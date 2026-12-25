# Numerical Methods Application (MATLAB App Designer)

## Features
- Root finding: Bisection, Fixed-point iteration, Newton
- Interpolation: Newton, Lagrange
- Regression: Linear, Power, Exponential (base e), Logarithmic
- Differentiation: Forward, Backward, Central difference
- Integration: Trapezoidal, Simpson's 1/3, Simpson's 3/8

## How to Run

**Requirements:** MATLAB and the Symbolic Math Toolbox

1. Clone the repository:
   ```bash
   git clone https://github.com/HungVulkan/PPT-Matlab-App.git
   ```
2. Open `app.mlapp` in MATLAB App Designer.
3. Add a `StartupFcn` so the app can find the computation functions. In the Component Browser, right-click the app node, choose **Callbacks → Add StartupFcn callback**, then insert:
   ```matlab
   addpath(fullfile(fileparts(mfilename('fullpath')), 'function'));
   ```
4. Save and click **Run**.
## Project Structure
- `docs/`: project report
- `function/`: computation functions
- `hinh_test/`: test screenshots
- `CK_SPDH.mlapp`: user interface

## Team Members
| Name | Student ID | Roles & Responsibilities |
| :--- | :--- | :--- |
| [**Vũ Quốc Hùng**](https://github.com/HungVulkan) | 24207015 | <ul><li>Github</li><li>Word Report</li><li>Final App Integration</li></ul> |
| [**Nguyễn Thanh Phú**](https://github.com/nthanhphu283) | 24207036 | <ul><li>Interpolation</li><li>Regression</li></ul> |
| [**Nguyễn Cao Sơn**](https://github.com/HermitSon) | 24207102 | <ul><li>Differentiation</li><li>Integration</li></ul> |
| **Nguyễn Thái Thành Đạt** | 24207088 | <ul><li>Root Finding</li><li>Technical Review</li></ul> |
