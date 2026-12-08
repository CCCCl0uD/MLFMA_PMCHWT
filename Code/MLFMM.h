// MLFMM.h
#pragma once
#ifndef MLFMM_H
#define MLFMM_H

#include "OCTree.h"
#include "RCSExportConfig.h"
#include "EMSource.h"
#include "GaussPoints.h"
#include "CalderonV1.h"
#include "NearFieldILUT.h"
#include <cstdint>
#include <optional>

class MLFMM {
public:
	enum class RunMode { Configured, AssembleOnly };

	MLFMM(
		const RCSExportConfig& cfg, int selectMatrixSolver,
		const std::vector<std::vector<OCTree::Node*>>& octreeNodes,
		const std::vector<std::vector<OCTree::nodePoint>>& octreeNodesDRvec_,
		const std::vector<RWGBase>& rwgs, const int maxLevel_,
		const gaussPoints& gausspoint, const double E0, const EMSource& wave,
		const CalderonGeometry* cpData = nullptr, RunMode runMode = RunMode::Configured);

	const std::vector<std::vector<OCTree::Node*>>& octreeNodes_;    // Octree节点索引
	const std::vector<std::vector<OCTree::nodePoint>>& octreeNodesDRvec_; // 远亲节点的向量(2, 3, ...., maxLevel_ - 1, maxLevel_)
	const std::vector<RWGBase>& rwgs;
	const int maxLevel_;                                            // 八叉树最大层级
	const double E0;
	const int integralEquType_;
	const int matrixSolverType_;
	const double cfieAlpha_;
	std::vector<int> L_k1;
	std::vector<int> L_k2;
	int levelSpan;                                        // 级数跨度
	int row;                                              // RWG基函数个数
	const gaussPoints& gausspoint;
	const EMSource& wave;

	/****************************************************************************************************************************/
	// ---- k1 角度网格 ----
	std::vector<std::vector<kp_Point>> kp_lvl_k1;            // 存储各层的kp值 (maxLevel_, maxLevel_-1,..., 3, 2)
	std::vector<std::vector<double>> theta_level_k1;         // 各层\theta取值 (maxLevel_, maxLevel_-1,..., 3, 2)
	std::vector<std::vector<double>> phi_level_k1;           // 各层\phi取值 (maxLevel_, maxLevel_-1,..., 3, 2)
	std::vector<std::vector<double>> WGL_k1;                 // 按照高斯-勒让德积分点取点的各点权重
	std::vector<double> WGL_phi_k1;                          // 存储各层的\phi方向权重

	// ---- k2 角度网格 ----
	std::vector<std::vector<kp_Point>> kp_lvl_k2;            // 存储各层的kp值 (maxLevel_, maxLevel_-1,..., 3, 2)
	std::vector<std::vector<double>> theta_level_k2;         // 各层\theta取值 (maxLevel_, maxLevel_-1,..., 3, 2)
	std::vector<std::vector<double>> phi_level_k2;           // 各层\phi取值 (maxLevel_, maxLevel_-1,..., 3, 2)
	std::vector<std::vector<double>> WGL_k2;                 // 按照高斯-勒让德积分点取点的各点权重
	std::vector<double> WGL_phi_k2;                          // 存储各层的\phi方向权重
	/****************************************************************************************************************************/
	std::vector<std::vector<InterpData>> interpol_k1;        // 第2层到第maxLevel_ - 1层插值矩阵
	std::vector<std::vector<InterpData>> interpol_k2;        // 第2层到第maxLevel_ - 1层插值矩阵

	// ---- k1 workspace (EFIE/CFIE) ----
	std::vector<std::vector<Complex3D>> Vsmi, Vfmj;                             // 储存基层聚合和解聚合矩阵的二维复数数组
	std::vector<std::vector<std::vector<std::complex<double>>>> TF;             // 储存各层转移因子矩阵的三维复数数组 (2, 3,..., maxLevel_ - 1, maxLevel_)
	std::vector<std::vector<std::vector<Complex3D>>> Sm, Bm;                        // 各层的聚合矩阵的三维复数数组 (2, 3,..., maxLevel_ - 1, maxLevel_)
	std::vector<std::vector<std::vector<Complex3D>>> Sm_J1, Bm_J1;
	std::vector<std::vector<std::vector<Complex3D>>> Sm_M1, Bm_M1;

	// ---- PMCHWT k2 workspace ----
	std::vector<std::vector<Complex3D>> Vsmi2, Vfmj2;
	std::vector<std::vector<std::vector<std::complex<double>>>> TF2;
	std::vector<std::vector<std::vector<Complex3D>>> Sm_J2, Bm_J2;
	std::vector<std::vector<std::vector<Complex3D>>> Sm_M2, Bm_M2;

	std::vector<std::vector<int>> Z_near_id;
	std::vector<std::vector<std::complex<double>>> Z_near;                      // 储存近场矩阵Z_near

	std::vector<std::complex<double>> Vm;                                       // 右边向量

	Stats::Context statistics_{};
	size_t computeMem();
	void matrix_solver(int n, std::complex<double> x[], std::complex<double> rhs[],
		int itr_max, int mr, double tol_abs, double tol_rel, bool requireConvergence = false, Stats::Context statistics = {});

private:
	std::optional<CalderonV1> calderon_;
	std::optional<NearFieldILUT> nearIlut_;

	void initNearILUT(const RCSExportConfig& cfg);
	void initPECWorkspace();
	void initDIEWorkspace();
	void mlfmm_Dual_Pec_Efie(const RCSExportConfig& cfg);
	void mlfmm_Mono_Pec_Efie(const RCSExportConfig& cfg);
	void mlfmm_Dual_Pec_Cfie(const RCSExportConfig& cfg);
	void mlfmm_Mono_Pec_Cfie(const RCSExportConfig& cfg);
	void mlfmm_Dual_Die_Pmchwt(const RCSExportConfig& cfg);
	void mlfmm_Mono_Die_Pmchwt(const RCSExportConfig& cfg);
};
void runGeometryMLFMAMoving(const RCSExportConfig& cfg, int matrixSolver,
	std::vector<Point>& points, std::vector<FaceElement>& faces, std::vector<RWGBase>& rwgs,
	const gaussPoints& gausspoint, double E0, const EMSource& wave, bool bothPolarizations,
	std::ostream* hOutput = nullptr, std::ostream* vOutput = nullptr);

#endif // MLFMM_H