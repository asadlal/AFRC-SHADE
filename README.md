# AFRC-SHADE (Augmented Forman-Ricci Curvature-Guided SHADE)

This repository is shared to support our journal submission. It includes the **MATLAB source code** of AFRC-SHADE and the **supplementary material**. Reuse or reproduction of this work requires prior permission from the authors. For inquiries, contact asad@njust.edu.cn

-----
## Method Overview Video

A short overview of AFRC-SHADE, explaining how Augmented Forman-Ricci curvature guides the optimization process and improves multi-level threshold selection for fundus image segmentation.

<div align="center">
 


https://github.com/user-attachments/assets/54a196b5-2259-4170-a855-0abee2f469ce



</div>


## 📂 Repository Structure

### 📂 `MATLAB Code`

This folder contains the **complete MATLAB implementation** of the Augmented Forman-Ricci Curvature-Guided SHADE algorithm.

  * **`AFRC_SHADE.m`**
    * The main AFRC-SHADE implementation file
    * Contains the core algorithm logic and optimization procedures
    * Ready to use for solving various optimization problems, including multi-level thresholding in fundus image segmentation

---

### 📂 `Supplementary Material`

This folder contains **experimental results and practical applications** demonstrating AFRC-SHADE's performance and effectiveness.

#### 📂 `CEC2017`

Contains **numerical results and convergence analysis** for the IEEE CEC2017 benchmark functions, demonstrating AFRC-SHADE's performance across different problem dimensions.

  * **📂 `CEC2017_10D`**
    * Numerical results for **10-dimensional CEC2017 benchmark functions**
    * Optimization metrics and performance comparisons
    * Performance evaluation on low-dimensional continuous optimization problems

  * **📂 `CEC2017_30D`**
    * Numerical results for **30-dimensional CEC2017 benchmark functions**
    * Optimization metrics and performance comparisons
    * Demonstrates AFRC-SHADE's scalability on moderate-dimensional problems

  * **📂 `CEC2017_50D`**
    * Numerical results for **50-dimensional CEC2017 benchmark functions**
    * Optimization metrics and performance comparisons
    * Evaluates AFRC-SHADE's performance on higher-dimensional optimization tasks

  * **📂 `CEC2017_100D`**
    * Numerical results for **100-dimensional CEC2017 benchmark functions**
    * Optimization metrics and performance comparisons
    * Evaluates AFRC-SHADE's performance on high-dimensional optimization tasks

  * **📂 `Ablation`**
    * Ablation study results on the **10-dimensional CEC2017 benchmark functions**
    * Performance comparison between AFRC-SHADE and its variants:
      * AFRC-SHADE-1: without curvature guidance
      * AFRC-SHADE-2: using only positive-curvature support
      * AFRC-SHADE-3: using only negative-curvature bridge pressure
    * Evaluates the contribution of curvature components to the proposed framework

  * **📂 `Parameter Sensitivity`**
    * Parameter sensitivity analysis of AFRC-SHADE on the **10-dimensional CEC2017 benchmark functions**
    * Contains experimental results for three key parameters:
      * **`K`**: sensitivity analysis of the neighborhood size used in graph construction
      * **`lambda`**: sensitivity analysis of the curvature-guided adjustment strength
      * **`F_min`**: sensitivity analysis of the minimum scale factor
    * Evaluates the influence of these parameters on AFRC-SHADE's optimization performance and supports the selection of their final settings

#### 📂 `Threshold Segmentation`

Contains **practical applications** of AFRC-SHADE in medical image processing, specifically for fundus image segmentation.

  * **📂 `Threshold values`**
    * Best threshold values obtained by AFRC-SHADE and other comparison algorithms for fundus image segmentation
    * Results demonstrating AFRC-SHADE's effectiveness compared to state-of-the-art methods in solving real-world optimization problems
    * Threshold values optimized using AFRC-SHADE and alternative algorithms for fundus image segmentation

  * **📂 `Segmented Fundus Images`**
    * Segmented fundus images produced using threshold values optimized by AFRC-SHADE and other comparison algorithms
    * Visual results comparing the quality of fundus image segmentation achieved by different methods
    * Practical output demonstrating AFRC-SHADE's application and comparative performance in medical image analysis

  * **📂 `Histogram`**
    * Histogram distributions generated from fundus images processed by AFRC-SHADE and other comparison algorithms
    * Intensity distribution analysis demonstrating AFRC-SHADE's effectiveness in histogram-based segmentation
    * Histogram data visualizations comparing the quality and distribution patterns achieved by different optimization methods
      
---

## 📧 Contact

For any inquiries or issues, please reach out to us at: asad@njust.edu.cn or huangbo@njust.edu.cn.
