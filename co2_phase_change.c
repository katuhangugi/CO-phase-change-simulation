#include "udf.h"
#include "sg.h"
#include "sg_mphase.h"
#include "flow.h"
#include "math.h"

/* CO₂临界参数 */
#define T_CRIT 304.25  /* 临界温度 K */
#define P_CRIT 7.377e6 /* 临界压力 Pa */
#define RHO_CRIT 467.6 /* 临界密度 kg/m³ */
#define R_CO2 188.9    /* CO₂气体常数 J/(kg·K) */
#define MW_CO2 44.01   /* 分子量 kg/kmol */

/* 相态定义 */
#define LIQUID_PHASE 0
#define VAPOR_PHASE 1
#define SUPERCRITICAL_PHASE 2

/* 传质系数 */
#define MASS_TRANSFER_COEFF 1e-3

/* 1. CO₂物性UDF - 密度 */
DEFINE_PROPERTY(co2_density, cell, thread)
{
    real temp, pressure, density;
    real x_liquid, x_vapor;

    temp = C_T(cell, thread);
    pressure = C_P(cell, thread);

    /* 获取液相和气相体积分数 */
    Thread *liquid_thread = THREAD_SUB_THREAD(thread, LIQUID_PHASE);
    Thread *vapor_thread = THREAD_SUB_THREAD(thread, VAPOR_PHASE);

    x_liquid = C_VOF(cell, liquid_thread);
    x_vapor = C_VOF(cell, vapor_thread);

    /* 判断相态并计算密度 */
    if (temp >= T_CRIT && pressure >= P_CRIT)
    {
        /* 超临界态 - 使用Peng-Robinson状态方程 */
        real a = 0.45724 * pow(R_CO2 * T_CRIT, 2) / P_CRIT;
        real b = 0.07780 * R_CO2 * T_CRIT / P_CRIT;
        real alpha = pow(1 + 0.37464 * (1 - sqrt(temp / T_CRIT)), 2);
        real A = a * alpha * pressure / (pow(R_CO2 * temp, 2));
        real B = b * pressure / (R_CO2 * temp);

        /* 求解压缩因子Z */
        real Z = 1.0; /* 初始猜测值 */
        int iter;
        for (iter = 0; iter < 50; iter++)
        {
            real f = Z * Z * Z - (1 - B) * Z * Z + (A - 3 * B * B - 2 * B) * Z - (A * B - B * B - B * B * B);
            real df = 3 * Z * Z - 2 * (1 - B) * Z + (A - 3 * B * B - 2 * B);
            real Z_new = Z - f / df;
            if (fabs(Z_new - Z) < 1e-6)
                break;
            Z = Z_new;
        }

        density = pressure * MW_CO2 / (Z * R_CO2 * temp * 1000);
    }
    else if (temp < T_CRIT)
    {
        /* 亚临界态 - 使用混合密度 */
        real rho_liquid = 1000.0 * (1.0 - 0.002 * (temp - 273.15)); /* 液相密度 */
        real rho_vapor = pressure * MW_CO2 / (R_CO2 * temp * 1000); /* 气相密度 */

        density = x_liquid * rho_liquid + x_vapor * rho_vapor;
    }
    else
    {
        /* 其他情况使用理想气体 */
        density = pressure * MW_CO2 / (R_CO2 * temp * 1000);
    }

    return density;
}

/* 2. CO₂物性UDF - 比热容 */
DEFINE_PROPERTY(co2_specific_heat, cell, thread)
{
    real temp, pressure, cp;

    temp = C_T(cell, thread);
    pressure = C_P(cell, thread);

    if (temp >= T_CRIT && pressure >= P_CRIT)
    {
        /* 超临界态比热容 */
        cp = 850.0 + 0.5 * (temp - T_CRIT);
    }
    else if (temp < T_CRIT)
    {
        /* 亚临界态比热容 */
        Thread *liquid_thread = THREAD_SUB_THREAD(thread, LIQUID_PHASE);
        real x_liquid = C_VOF(cell, liquid_thread);

        real cp_liquid = 2000.0 + 1.5 * (temp - 273.15);
        real cp_vapor = 850.0 + 0.3 * (temp - 273.15);

        cp = x_liquid * cp_liquid + (1 - x_liquid) * cp_vapor;
    }
    else
    {
        cp = 850.0 + 0.3 * (temp - 273.15);
    }

    return cp;
}

/* 3. CO₂物性UDF - 粘度 */
DEFINE_PROPERTY(co2_viscosity, cell, thread)
{
    real temp, pressure, viscosity;

    temp = C_T(cell, thread);
    pressure = C_P(cell, thread);

    if (temp >= T_CRIT && pressure >= P_CRIT)
    {
        /* 超临界态粘度 */
        viscosity = 1.5e-5 * pow(temp / T_CRIT, 0.6) * pow(pressure / P_CRIT, 0.1);
    }
    else
    {
        Thread *liquid_thread = THREAD_SUB_THREAD(thread, LIQUID_PHASE);
        real x_liquid = C_VOF(cell, liquid_thread);

        real mu_liquid = 1e-4 * exp(-10.0 * (temp - 273.15) / T_CRIT);
        real mu_vapor = 1.5e-5 * pow(temp / 273.15, 0.7);

        viscosity = x_liquid * mu_liquid + (1 - x_liquid) * mu_vapor;
    }

    return viscosity;
}

/* 4. 相变传质源项UDF */
DEFINE_SOURCE(phase_change_mass_source, cell, thread, dS, eqn)
{
    real temp, pressure, source;
    real x_liquid, x_vapor;
    real sat_pressure, mass_transfer_rate;

    temp = C_T(cell, thread);
    pressure = C_P(cell, thread);

    Thread *liquid_thread = THREAD_SUB_THREAD(thread, LIQUID_PHASE);
    Thread *vapor_thread = THREAD_SUB_THREAD(thread, VAPOR_PHASE);

    x_liquid = C_VOF(cell, liquid_thread);
    x_vapor = C_VOF(cell, vapor_thread);

    source = 0.0;
    dS[eqn] = 0.0;

    if (temp < T_CRIT)
    {
        /* 亚临界区域 - 蒸发/冷凝 */
        /* Antoine方程计算饱和蒸汽压 */
        real A = 22.5898, B = 3103.39, C = -0.16;
        sat_pressure = exp(A - B / (temp + C)) * 1e5; /* 转换为Pa */

        if (pressure > sat_pressure && x_vapor > 0.01)
        {
            /* 冷凝：气相->液相 */
            mass_transfer_rate = MASS_TRANSFER_COEFF * (pressure - sat_pressure) / sat_pressure;
            source = -mass_transfer_rate * x_vapor; /* 气相损失质量 */
        }
        else if (pressure < sat_pressure && x_liquid > 0.01)
        {
            /* 蒸发：液相->气相 */
            mass_transfer_rate = MASS_TRANSFER_COEFF * (sat_pressure - pressure) / sat_pressure;
            source = mass_transfer_rate * x_liquid; /* 气相获得质量 */
        }
    }
    else if (temp >= T_CRIT && pressure >= P_CRIT)
    {
        /* 超临界区域 - 相变到超临界态 */
        real transition_rate = MASS_TRANSFER_COEFF *
                               (temp - T_CRIT) / T_CRIT *
                               (pressure - P_CRIT) / P_CRIT;

        if (x_liquid > 0.01)
        {
            /* 液相->超临界 */
            source = transition_rate * x_liquid;
        }
        if (x_vapor > 0.01)
        {
            /* 气相->超临界 */
            source += transition_rate * x_vapor;
        }
    }

    return source;
}

/* 5. 相变能量源项UDF */
DEFINE_SOURCE(phase_change_energy_source, cell, thread, dS, eqn)
{
    real temp, pressure, energy_source;
    real x_liquid, x_vapor;
    real latent_heat, mass_transfer_rate;

    temp = C_T(cell, thread);
    pressure = C_P(cell, thread);

    Thread *liquid_thread = THREAD_SUB_THREAD(thread, LIQUID_PHASE);
    Thread *vapor_thread = THREAD_SUB_THREAD(thread, VAPOR_PHASE);

    x_liquid = C_VOF(cell, liquid_thread);
    x_vapor = C_VOF(cell, vapor_thread);

    energy_source = 0.0;
    dS[eqn] = 0.0;

    /* 相变潜热 */
    latent_heat = 234000.0 * (1.0 - temp / T_CRIT); /* J/kg */

    if (temp < T_CRIT)
    {
        /* 亚临界区域相变 */
        real sat_pressure = exp(22.5898 - 3103.39 / (temp - 0.16)) * 1e5;

        if (pressure > sat_pressure && x_vapor > 0.01)
        {
            /* 冷凝放热 */
            mass_transfer_rate = MASS_TRANSFER_COEFF * (pressure - sat_pressure) / sat_pressure;
            energy_source = mass_transfer_rate * x_vapor * latent_heat;
        }
        else if (pressure < sat_pressure && x_liquid > 0.01)
        {
            /* 蒸发吸热 */
            mass_transfer_rate = MASS_TRANSFER_COEFF * (sat_pressure - pressure) / sat_pressure;
            energy_source = -mass_transfer_rate * x_liquid * latent_heat;
        }
    }
    else if (temp >= T_CRIT && pressure >= P_CRIT)
    {
        /* 超临界相变 */
        real transition_energy = 50000.0; /* J/kg 超临界相变能 */
        real transition_rate = MASS_TRANSFER_COEFF *
                               (temp - T_CRIT) / T_CRIT *
                               (pressure - P_CRIT) / P_CRIT;

        energy_source = -transition_rate * (x_liquid + x_vapor) * transition_energy;
    }

    return energy_source;
}

/* 6. 压力梯度UDF */
DEFINE_SOURCE(pressure_gradient_source, cell, thread, dS, eqn)
{
    real temp, pressure, rho, source;
    real dT_dt, drho_dt;

    temp = C_T(cell, thread);
    pressure = C_P(cell, thread);
    rho = C_R(cell, thread);

    /* 计算温度变化率 */
    dT_dt = (temp - 273.15) / 1.0; /* 假设1秒内升温 */

    /* 计算密度变化率 */
    drho_dt = 0.0;
    if (temp < T_CRIT)
    {
        /* 亚临界区域 */
        drho_dt = -rho * 0.01 * dT_dt; /* 密度随温度减小 */
    }
    else if (temp >= T_CRIT && pressure >= P_CRIT)
    {
        /* 超临界区域 */
        drho_dt = rho * 0.005 * dT_dt; /* 密度随温度和压力变化 */
    }

    /* 压力源项 */
    source = -drho_dt * R_CO2 * temp / MW_CO2 * 1000;

    /* 目标压力控制 */
    real target_pressure = 1e8; /* 100 MPa */
    real time_scale = 1.0;      /* 1秒达到目标压力 */

    source += (target_pressure - pressure) / time_scale;

    dS[eqn] = -1.0 / time_scale;

    return source;
}

/* 7. 初始化UDF */
DEFINE_INIT(initialize_co2_phase, domain)
{
    Thread *thread;
    cell_t cell;

    thread_loop_c(thread, domain)
    {
        if (FLUID_THREAD_P(thread))
        {
            begin_c_loop(cell, thread)
            {
                /* 初始温度：亚临界 */
                C_T(cell, thread) = 280.0; /* K */

                /* 初始压力：亚临界 */
                C_P(cell, thread) = 5e6; /* Pa */

                /* 初始相分布：液气比1:1 */
                Thread *liquid_thread = THREAD_SUB_THREAD(thread, LIQUID_PHASE);
                Thread *vapor_thread = THREAD_SUB_THREAD(thread, VAPOR_PHASE);

                C_VOF(cell, liquid_thread) = 0.5;
                C_VOF(cell, vapor_thread) = 0.5;

                /* 初始速度为0 */
                C_U(cell, thread) = 0.0;
                C_V(cell, thread) = 0.0;
            }
            end_c_loop(cell, thread)
        }
    }
}

/* 8. 自定义输出UDF */
DEFINE_ON_DEMAND(output_phase_info)
{
    Domain *domain = Get_Domain(1);
    Thread *thread;
    cell_t cell;
    real total_liquid = 0.0, total_vapor = 0.0, total_supercritical = 0.0;
    real avg_temp = 0.0, avg_pressure = 0.0;
    int cell_count = 0;

    thread_loop_c(thread, domain)
    {
        if (FLUID_THREAD_P(thread))
        {
            begin_c_loop(cell, thread)
            {
                real temp = C_T(cell, thread);
                real pressure = C_P(cell, thread);

                Thread *liquid_thread = THREAD_SUB_THREAD(thread, LIQUID_PHASE);
                Thread *vapor_thread = THREAD_SUB_THREAD(thread, VAPOR_PHASE);

                real x_liquid = C_VOF(cell, liquid_thread);
                real x_vapor = C_VOF(cell, vapor_thread);

                total_liquid += x_liquid;
                total_vapor += x_vapor;

                if (temp >= T_CRIT && pressure >= P_CRIT)
                {
                    total_supercritical += (1.0 - x_liquid - x_vapor);
                }

                avg_temp += temp;
                avg_pressure += pressure;
                cell_count++;
            }
            end_c_loop(cell, thread)
        }
    }

    if (cell_count > 0)
    {
        avg_temp /= cell_count;
        avg_pressure /= cell_count;
        total_liquid /= cell_count;
        total_vapor /= cell_count;
        total_supercritical /= cell_count;

        Message("\n=== CO₂相变模拟状态 ===\n");
        Message("平均温度: %.2f K\n", avg_temp);
        Message("平均压力: %.2f MPa\n", avg_pressure / 1e6);
        Message("液相体积分数: %.4f\n", total_liquid);
        Message("气相体积分数: %.4f\n", total_vapor);
        Message("超临界体积分数: %.4f\n", total_supercritical);
        Message("========================\n");
    }
}

;
;
Fluent调试验证脚本 - 超临界CO₂相变模拟;
;
使用方法：在Fluent TUI中执行(load "debug_script.scm")

    ;
; 1. 初始设置验证
(define (check-initial-setup)
  (display "=== 初始设置检查 ===\n")
  
  ;; 检查多相流模型
  (if (> (length (get-phases)) 1)
    (display "✓ 多相流模型已启用\n")
    (display "✗ 多相流模型未启用\n"))
  
  ;; 检查能量方程
  (if (energy-equation-enabled?)
    (display "✓ 能量方程已启用\n")
    (display "✗ 能量方程未启用\n"))
  
  ;; 检查时间格式
  (if (transient?)
    (display "✓ 瞬态求解已启用\n")
    (display "✗ 瞬态求解未启用\n"))
  
  ;; 检查UDF加载
  (if (udf-loaded?)
    (display "✓ UDF已加载\n")
    (display "✗ UDF未加载\n"))
  
  (display "==================\n\n"))

;
; 2. 相变监控函数
(define (monitor-phase-change)
  (display "=== 相变状态监控 ===\n")
  
  (let ((domain (get-domain 1)))
    (let ((total-liquid 0.0)
          (total-vapor 0.0)
          (total-supercritical 0.0)
          (avg-temp 0.0)
          (avg-pressure 0.0)
          (max-temp 0.0)
          (max-pressure 0.0)
          (cell-count 0))
      
      ;; 遍历所有单元
      (for-each-cell domain
        (lambda (cell thread)
          (let ((temp (cell-temperature cell thread))
                (pressure (cell-pressure cell thread))
                (x-liquid (cell-volume-fraction cell thread 0))
                (x-vapor (cell-volume-fraction cell thread 1)))
            
            (set! total-liquid (+ total-liquid x-liquid))
            (set! total-vapor (+ total-vapor x-vapor))
            
            ;; 判断超临界态
            (if (and (>= temp 304.25) (>= pressure 7.377e6))
              (set! total-supercritical (+ total-supercritical 1.0)))
            
            (set! avg-temp (+ avg-temp temp))
            (set! avg-pressure (+ avg-pressure pressure))
            
            (if (> temp max-temp) (set! max-temp temp))
            (if (> pressure max-pressure) (set! max-pressure pressure))
            
            (set! cell-count (+ cell-count 1)))))
      
      ;; 计算平均值
      (if (> cell-count 0)
        (begin
          (set! avg-temp (/ avg-temp cell-count))
          (set! avg-pressure (/ avg-pressure cell-count))
          (set! total-liquid (/ total-liquid cell-count))
          (set! total-vapor (/ total-vapor cell-count))
          (set! total-supercritical (/ total-supercritical cell-count))
          
          (display (format "平均温度: ~a K\n" avg-temp))
          (display (format "平均压力: ~a MPa\n" (/ avg-pressure 1e6)))
          (display (format "最高温度: ~a K\n" max-temp))
          (display (format "最高压力: ~a MPa\n" (/ max-pressure 1e6)))
          (display (format "液相体积分数: ~a\n" total-liquid))
          (display (format "气相体积分数: ~a\n" total-vapor))
          (display (format "超临界区域比例: ~a\n" total-supercritical))
          
          ;; 判断相变进展
          (cond
            ((< avg-temp 304.25) (display "状态: 亚临界区域\n"))
            ((and (>= avg-temp 304.25) (< avg-pressure 7.377e6)) (display "状态: 超临界温度，亚临界压力\n"))
            ((and (< avg-temp 304.25) (>= avg-pressure 7.377e6)) (display "状态: 亚临界温度，超临界压力\n"))
            (else (display "状态: 超临界区域\n")))))))
  
  (display "==================\n\n"))

;
;
3. 收敛性检查(define(check - convergence)(display "=== 收敛性检查 ===\n")

                  (let((residuals(get - residuals)))(display(format "连续性方程残差: ~a\n"(car residuals)))(display(format "X动量方程残差: ~a\n"(cadr residuals)))(display(format "Y动量方程残差: ~a\n"(caddr residuals)))(display(format "能量方程残差: ~a\n"(cadddr residuals)))

                       (if (< (apply max residuals)1e-6)(display "✓ 收敛标准满足\n")(display "✗ 收敛标准不满足\n")))

                      (display "==================\n\n"))

    ;
; 4. 物性验证
(define (validate-properties)
  (display "=== 物性验证 ===\n")
  
  (let ((domain (get-domain 1)))
    (for-each-cell domain
      (lambda (cell thread)
        (let ((temp (cell-temperature cell thread))
              (pressure (cell-pressure cell thread))
              (density (cell-density cell thread))
              (viscosity (cell-viscosity cell thread)))
          
          ;; 检查物性合理性
          (if (or (< density 0) (> density 2000))
            (display (format "警告: 单元密度异常 ~a kg/m³\n" density)))
          
          (if (or (< viscosity 0) (> viscosity 1e-2))
            (display (format "警告: 单元粘度异常 ~a Pa·s\n" viscosity)))
          
          (if (< temp 200)
            (display (format "警告: 单元温度过低 ~a K\n" temp)))
          
          (if (> pressure 2e8)
            (display (format "警告: 单元压力过高 ~a Pa\n" pressure)))))))
  
  (display "==================\n\n"))

;
; 5. 质量守恒检查
(define (check-mass-conservation)
  (display "=== 质量守恒检查 ===\n")
  
  (let ((domain (get-domain 1))
        (total-mass-liquid 0.0)
        (total-mass-vapor 0.0)
        (total-volume 0.0))
    
    (for-each-cell domain
      (lambda (cell thread)
        (let ((volume (cell-volume cell thread))
              (density (cell-density cell thread))
              (x-liquid (cell-volume-fraction cell thread 0))
              (x-vapor (cell-volume-fraction cell thread 1)))
          
          (set! total-volume (+ total-volume volume))
          (set! total-mass-liquid (+ total-mass-liquid (* density x-liquid volume)))
          (set! total-mass-vapor (+ total-mass-vapor (* density x-vapor volume))))))
    
    (let ((total-mass (+ total-mass-liquid total-mass-vapor)))
      (display (format "总体积: ~a m³\n" total-volume))
      (display (format "液相质量: ~a kg\n" total-mass-liquid))
      (display (format "气相质量: ~a kg\n" total-mass-vapor))
      (display (format "总质量: ~a kg\n" total-mass))
      (display (format "平均密度: ~a kg/m³\n" (/ total-mass total-volume)))))
  
  (display "==================\n\n"))

;
;
6. 自动化调试流程(define(auto - debug)(display "\n========== 自动调试开始 ==========\n")

                      ;
                  ; 步骤1 : 初始检查(check - initial - setup)

                      ;
                  ; 步骤2 : 物性验证(validate - properties)

                      ;
                  ; 步骤3 : 质量守恒(check - mass - conservation)

                      ;
                  ; 步骤4 : 相变监控(monitor - phase - change)

                      ;
                  ; 步骤5 : 收敛检查(check - convergence)

                      (display "========== 自动调试完成 ==========\n\n"))

    ;
;
7. 求解控制函数(define(solve - with - monitoring time - steps)(display "=== 开始求解（带监控） ===\n")

                    (let((step 0))(while (< step time - steps)(begin;; 执行一个时间步(solve - time - step)(set !step(+step 1))

                                                                   ;
                                                               ; 每10步监控一次(if (= (modulo step 10)0)(begin(display(format "\n--- 时间步 ~a ---\n" step))(monitor - phase - change)(check - convergence)))

                                                                   ;
                                                               ; 检查是否达到目标压力(let((max - pressure(get - max - pressure)))(if (>= max - pressure 1e8)(begin(display "✓ 达到目标压力100 MPa\n")(set !step time - steps))))))))

    ;
; 8. 辅助函数定义
(define (get-max-pressure)
  (let ((domain (get-domain 1))
        (max-p 0.0))
    (for-each-cell domain
      (lambda (cell thread)
        (let ((pressure (cell-pressure cell thread)))
          (if (> pressure max-p)
            (set! max-p pressure)))))
    max-p))

(define (get-min-temperature)
  (let ((domain (get-domain 1))
        (min-t 1000.0))
    (for-each-cell domain
      (lambda (cell thread)
        (let ((temp (cell-temperature cell thread)))
          (if (< temp min-t)
            (set! min-t temp)))))
    min-t))

;
; 9. 相变进度分析
(define (analyze-phase-transition)
  (display "=== 相变进度分析 ===\n")
  
  (let ((domain (get-domain 1))
        (subcritical-cells 0)
        (transitional-cells 0)
        (supercritical-cells 0)
        (total-cells 0))
    
    (for-each-cell domain
      (lambda (cell thread)
        (let ((temp (cell-temperature cell thread))
              (pressure (cell-pressure cell thread)))
          
          (set! total-cells (+ total-cells 1))
          
          (cond
            ((and (< temp 304.25) (< pressure 7.377e6))
             (set! subcritical-cells (+ subcritical-cells 1)))
            ((or (and (>= temp 304.25) (< pressure 7.377e6))
                 (and (< temp 304.25) (>= pressure 7.377e6)))
             (set! transitional-cells (+ transitional-cells 1)))
            (else
             (set! supercritical-cells (+ supercritical-cells 1)))))))
    
    (display (format "亚临界区域单元: ~a (~a%)\n" 
                     subcritical-cells 
                     (* 100 (/ subcritical-cells total-cells))))
    (display (format "过渡区域单元: ~a (~a%)\n" 
                     transitional-cells 
                     (* 100 (/ transitional-cells total-cells))))
    (display (format "超临界区域单元: ~a (~a%)\n" 
                     supercritical-cells 
                     (* 100 (/ supercritical-cells total-cells))))
    
    ;; 相变完成度
    (let ((completion (/ supercritical-cells total-cells)))
      (display (format "相变完成度: ~a%\n" (* 100 completion)))
      
      (cond
        ((< completion 0.1) (display "状态: 相变初期\n"))
        ((< completion 0.5) (display "状态: 相变中期\n"))
        ((< completion 0.9) (display "状态: 相变后期\n"))
        (else (display "状态: 相变基本完成\n")))))
  
  (display "==================\n\n"))

;
;
10. 主控制函数(define(main - control)(display "超临界CO₂相变模拟 - 调试控制系统\n")(display "可用命令:\n")(display "  (auto-debug) - 自动调试\n")(display "  (monitor-phase-change) - 相变监控\n")(display "  (check-convergence) - 收敛检查\n")(display "  (validate-properties) - 物性验证\n")(display "  (check-mass-conservation) - 质量守恒检查\n")(display "  (analyze-phase-transition) - 相变进度分析\n")(display "  (solve-with-monitoring n) - 求解n步并监控\n")(display "\n开始自动调试...\n"))

    ;
;
启动主控制(main - control)
(auto - debug)