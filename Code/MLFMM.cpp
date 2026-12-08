// MLFMM.cpp
#include "MLFMM.h"
#include "AlgoFMM.h"
#include "AlgoMLFMM.h"
#include "GMRES.h"
#include "CGS.h"
#include "RWGGenerator.h"
#include "SolverVectorOps.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include "ProcessFMM.h"
#include "ProcessMLFMM.h"
#include "Zmartix.h"
#include "Vm.h"
#include "RCS.h"

/**************************************************************************************************/
/**************************************************************************************************/
MLFMM::MLFMM(
	const RCSExportConfig& cfg, int selectMatrixSolver,
	const std::vector<std::vector<OCTree::Node*>>& octreeNodes,
	const std::vector<std::vector<OCTree::nodePoint>>& octreeNodesDRvec_,
	const std::vector<RWGBase>& rwgs, const int maxLevel_,
	const gaussPoints& gausspoint, const double E0, const EMSource& wave,
	const CalderonGeometry* cpData, RunMode runMode)
	: octreeNodes_(octreeNodes), octreeNodesDRvec_(octreeNodesDRvec_), rwgs(rwgs), maxLevel_(maxLevel_), gausspoint(gausspoint), E0(E0), wave(wave), integralEquType_(static_cast<int>(cfg.integralEqu)), matrixSolverType_(selectMatrixSolver), cfieAlpha_(cfg.cfieAlpha)
{
	statistics_ = cfg.statistics;
	Stats::ScopeTimer pipelineTimer(statistics_);
	if (auto* record = Stats::record(statistics_)) {
		record->solverIsGmres = matrixSolverType_ == 0;
		record->ilutEnabled = cfg.useNearILUT;
	}
	const auto sampleMemory = [&] {
		if (statistics_.owner)
			Stats::observeMemory(statistics_, Stats::MemoryKind::AlgorithmEstimate,
				computeMem(), Stats::MemoryBasis::LegacyPartialStorage);
	};
	cfg.validateNearILUT(selectMatrixSolver);
	// Compute base data: k, top level theta, L, levelSpan
	// Compute Vsmi/Vfmj matrices theta/phi angles and weights from maxLevel_ down to level 2
	AlgoMLFMM::computeBase_MLFMM(octreeNodes_, wave.k1_abs(), wave.k2_abs(), integralEquType_, maxLevel_, static_cast<int>(rwgs.size()), L_k1, L_k2, row, levelSpan,
		WGL_k1, WGL_k2, WGL_phi_k1, WGL_phi_k2, theta_level_k1, theta_level_k2, phi_level_k1, phi_level_k2, kp_lvl_k1, kp_lvl_k2);

	if (integralEquType_ != 2) {
		// k1: TF1
		AlgoMLFMM::computeTransferFactorMatrix(TF, octreeNodesDRvec_, kp_lvl_k1, L_k1, maxLevel_, wave.k1(), statistics_);

		// k1: Interpolation matrix
		AlgoMLFMM::computeInterpolationMatrix(interpol_k1, kp_lvl_k1, theta_level_k1, phi_level_k1, maxLevel_, statistics_);

		if (integralEquType_ == 0) {
			// k1: Vsmi/Vfmj
			ProcessFMM::computeVsmi_Vfmj_Efie(Vsmi, Vfmj, octreeNodes_[maxLevel_],
				kp_lvl_k1[0], wave, row, gausspoint, cfieAlpha_, true, statistics_);// Compute Vsmi and Vfmj (EFIE)

			// k1: Z_near (2N × 2N)
			Zmartix::computeZ_fmm_pec_efie(octreeNodes_[maxLevel_], rwgs, Z_near, Z_near_id,
				row, wave, gausspoint, true, statistics_);

			initPECWorkspace();
			sampleMemory();
			if (runMode == RunMode::AssembleOnly) return;

			if (cfg.monoDual == MonoDual::Dual) {
				mlfmm_Dual_Pec_Efie(cfg);
			}
			if (cfg.monoDual == MonoDual::Mono) {
				mlfmm_Mono_Pec_Efie(cfg);
			}
		}

		if (integralEquType_ == 1) {
			// k1: Vsmi/Vfmj
			ProcessFMM::computeVsmi_Vfmj_Cfie(Vsmi, Vfmj, octreeNodes_[maxLevel_],
				kp_lvl_k1[0], wave, row, gausspoint, cfieAlpha_, true, statistics_);// Compute Vsmi and Vfmj (CFIE)

			// k1: Z_near (N x N)
			Zmartix::computeZ_fmm_pec_cfie(octreeNodes_[maxLevel_], rwgs, Z_near, Z_near_id,
				row, wave, gausspoint, cfieAlpha_, true, statistics_);

			initPECWorkspace();
			initNearILUT(cfg);
			sampleMemory();
			if (runMode == RunMode::AssembleOnly) return;

			if (cfg.monoDual == MonoDual::Dual) {
				mlfmm_Dual_Pec_Cfie(cfg);
			}
			if (cfg.monoDual == MonoDual::Mono) {
				mlfmm_Mono_Pec_Cfie(cfg);
			}
		}
	}
	else {
		// k1: Vsmi/Vfmj
		ProcessFMM::computeVsmi_Vfmj_Die(Vsmi, Vfmj,
			octreeNodes_[maxLevel_], kp_lvl_k1[0], wave.k1(), row, gausspoint,
			cfieAlpha_, true, statistics_);

		// k2: Vsmi2/Vfmj2
		ProcessFMM::computeVsmi_Vfmj_Die(Vsmi2, Vfmj2,
			octreeNodes_[maxLevel_], kp_lvl_k2[0], wave.k2(), row, gausspoint,
			cfieAlpha_, true, statistics_);

		// k1: TF1
		AlgoMLFMM::computeTransferFactorMatrix(TF, octreeNodesDRvec_, kp_lvl_k1,
			L_k1, maxLevel_, wave.k1(), statistics_);

		// k2: TF2
		AlgoMLFMM::computeTransferFactorMatrix(TF2, octreeNodesDRvec_, kp_lvl_k2,
			L_k2, maxLevel_, wave.k2(), statistics_);

		// k1: Interpolation matrix
		AlgoMLFMM::computeInterpolationMatrix(interpol_k1, kp_lvl_k1,
			theta_level_k1, phi_level_k1, maxLevel_, statistics_);

		// k2: Interpolation matrix
		AlgoMLFMM::computeInterpolationMatrix(interpol_k2, kp_lvl_k2,
			theta_level_k2, phi_level_k2, maxLevel_, statistics_);

		// PMCHWT: Z_near (2N × 2N CSR)
		Zmartix::computeZ_fmm_die_pmchwt(octreeNodes_[maxLevel_], rwgs, Z_near, Z_near_id,
			row, wave, gausspoint, true, statistics_);

		initDIEWorkspace();
		if (cpData) calderon_.emplace(*cpData, wave, gausspoint, cfg.nasPath, statistics_);
		sampleMemory();
		if (runMode == RunMode::AssembleOnly) return;

		if (cfg.monoDual == MonoDual::Dual) {
			mlfmm_Dual_Die_Pmchwt(cfg);
		}
		if (cfg.monoDual == MonoDual::Mono) {
			mlfmm_Mono_Die_Pmchwt(cfg);
		}
	}
	sampleMemory();
}

void MLFMM::initNearILUT(const RCSExportConfig& cfg) {
    if (!cfg.useNearILUT) return;
    cfg.validateNearILUT(matrixSolverType_);
    if (integralEquType_ != static_cast<int>(IntegralEquation::CFIE) || calderon_)
        throw std::invalid_argument("Near ILUT requires the CFIE branch without Calderon");
    if (row <= 0)
        throw std::length_error("Near ILUT requires a positive CFIE dimension");
    Stats::ScopedStageTimer setupTimer(statistics_, Stats::Stage::IlutSetup);
    nearIlut_.emplace(row, Z_near, Z_near_id, cfg.ilutDropTol, cfg.ilutFillFactor);
    setupTimer.stop();
    Stats::observeMemory(statistics_, Stats::MemoryKind::IlutFactorPayload,
        nearIlut_->factorPayloadBytes(), Stats::MemoryBasis::FactorPayload);
    std::cout << "Near ILUT: Eigen=3.4.0, equation=CFIE, n=" << nearIlut_->size()
              << ", droptol=" << cfg.ilutDropTol
              << ", fillfactor=" << cfg.ilutFillFactor
              << ", nnz_near=" << nearIlut_->inputNonZeros()
              << ", nnz_LU=" << nearIlut_->factorNonZeros()
              << ", min_pivot_ratio=" << nearIlut_->minPivotRatio()
              << '\n';
}

void MLFMM::initPECWorkspace() {
	int lvl = maxLevel_ - 1;
	// ---- k1 ----
	Sm.resize(lvl);
	Bm.resize(lvl);
	for (int level = 0; level < lvl; ++level) {
		int nodes = static_cast<int>(octreeNodes_[level + 2].size());
		int rev = levelSpan - 1 - level;
		int kp = static_cast<int>(kp_lvl_k1[rev].size());
		Sm[level].resize(nodes);
		Bm[level].resize(nodes);
		for (int node = 0; node < nodes; ++node) {
			Sm[level][node].assign(kp, Complex3D());
			Bm[level][node].assign(kp, Complex3D());
		}
	}
}

void MLFMM::initDIEWorkspace() {
	const int lvl = maxLevel_ - 1;

	auto initWork = [&](std::vector<std::vector<std::vector<Complex3D>>>& SmWork,
		std::vector<std::vector<std::vector<Complex3D>>>& BmWork,
		const std::vector<std::vector<kp_Point>>& kpLevel) {
			SmWork.resize(lvl);
			BmWork.resize(lvl);

			for (int level = 0; level < lvl; ++level) {
				const int nodes = static_cast<int>(octreeNodes_[level + 2].size());
				const int rev = levelSpan - 1 - level;
				const int kp = static_cast<int>(kpLevel[rev].size());

				SmWork[level].resize(nodes);
				BmWork[level].resize(nodes);

				for (int node = 0; node < nodes; ++node) {
					SmWork[level][node].assign(kp, Complex3D{});
					BmWork[level][node].assign(kp, Complex3D{});
				}
			}
		};

	initWork(Sm_J1, Bm_J1, kp_lvl_k1);
	initWork(Sm_M1, Bm_M1, kp_lvl_k1);
	initWork(Sm_J2, Bm_J2, kp_lvl_k2);
	initWork(Sm_M2, Bm_M2, kp_lvl_k2);
}

size_t MLFMM::computeMem() {
	size_t memBase = my_memory::memory2D<kp_Point>(kp_lvl_k1) + my_memory::memory2D<double>(theta_level_k1) + my_memory::memory2D<double>(phi_level_k1) +
		my_memory::memory2D<double>(WGL_k1) + my_memory::memory1D<double>(WGL_phi_k1);
	size_t memVsmi_Vfmi = my_memory::memory2D<Complex3D>(Vsmi) + my_memory::memory2D<Complex3D>(Vfmj);
	size_t memTF = my_memory::memory3D<std::complex<double>>(TF);
	size_t memZ_near = my_memory::memory2D<std::complex<double>>(Z_near) +
		my_memory::memory2D<int>(Z_near_id);
	const size_t memNearILUT = nearIlut_ ? static_cast<size_t>(nearIlut_->factorPayloadBytes()) : 0;
	size_t memInterp = my_memory::memory2D<InterpData>(interpol_k1);
	size_t memSm_Bm = my_memory::memory3D<Complex3D>(Sm) + my_memory::memory3D<Complex3D>(Bm);
	size_t memV = my_memory::memory1D<std::complex<double>>(Vm);
	if (integralEquType_ == 2) {
		memBase += my_memory::memory2D<kp_Point>(kp_lvl_k2) + my_memory::memory2D<double>(theta_level_k2) + my_memory::memory2D<double>(phi_level_k2) +
			my_memory::memory2D<double>(WGL_k2) + my_memory::memory1D<double>(WGL_phi_k2);
		memVsmi_Vfmi += my_memory::memory2D<Complex3D>(Vsmi2) + my_memory::memory2D<Complex3D>(Vfmj2);
		memTF += my_memory::memory3D<std::complex<double>>(TF2);
		memInterp += my_memory::memory2D<InterpData>(interpol_k2);
		memSm_Bm += my_memory::memory3D<Complex3D>(Sm_J1) + my_memory::memory3D<Complex3D>(Bm_J1)
			+ my_memory::memory3D<Complex3D>(Sm_M1) + my_memory::memory3D<Complex3D>(Bm_M1)
			+ my_memory::memory3D<Complex3D>(Sm_J2) + my_memory::memory3D<Complex3D>(Bm_J2)
			+ my_memory::memory3D<Complex3D>(Sm_M2) + my_memory::memory3D<Complex3D>(Bm_M2);
	}
	return memBase + memVsmi_Vfmi + memTF + memZ_near + memInterp + memSm_Bm + memV + memNearILUT;
}

void MLFMM::matrix_solver(int n, std::complex<double> x[], std::complex<double> rhs[],
	int itr_max, int mr, double tol_abs, double tol_rel, bool requireConvergence, Stats::Context statistics) {
	const auto context = statistics.owner ? statistics : statistics_;
	auto* stats = Stats::record(context);
	auto* totals = stats ? &stats->gmres : nullptr;
	Stats::RhsTimer rhsTimer(context);
	const int EquType_ = integralEquType_;
	if (n != (EquType_ == 2 ? 2LL * row : row)) {
		throw std::invalid_argument("MLFMM matrix_solver dimension does not match the equation");
	}

	auto ax = [this, EquType_](int n, const std::complex<double>* x, std::complex<double>* w) {
		// ============ PEC ============
		if (EquType_ != 2) {
			const int maxlvl = maxLevel_;

			const int tN_k1 = static_cast<int>(theta_level_k1[0].size());
			const int pN_k1 = static_cast<int>(phi_level_k1[0].size());
			const int nodeNum = static_cast<int>(octreeNodes_[maxlvl].size());

			const std::complex<double> k_ = wave.k1();
			const std::complex<double> eta_ = wave.eta1();

			ProcessMLFMM::clearSmBm(Sm, Bm);
			ProcessMLFMM::mexp(Sm, octreeNodes_[maxlvl], Vsmi, kp_lvl_k1[0], x, 0, maxlvl);
			ProcessMLFMM::m2m(Sm, octreeNodes_, kp_lvl_k1, interpol_k1, maxlvl, levelSpan, wave.k1());
			ProcessMLFMM::m2l(Sm, Bm, octreeNodes_, TF, kp_lvl_k1, WGL_k1, WGL_phi_k1, phi_level_k1, maxlvl, levelSpan);
			ProcessMLFMM::l2l(Bm, octreeNodes_, kp_lvl_k1, phi_level_k1, interpol_k1, maxlvl, levelSpan, wave.k1());

#pragma omp parallel for schedule(dynamic)
			for (int nodeIdx = 0; nodeIdx < nodeNum; ++nodeIdx) {
				OCTree::Node* node = octreeNodes_[maxlvl][nodeIdx];
				const int rwgNum = static_cast<int>(node->rwgIndices.size());
				const auto& B = Bm[maxlvl - 2][nodeIdx];

				for (int r = 0; r < rwgNum; ++r) {
					int rwgid = node->rwgIndices[r]->rwgid;
					const auto& V = Vfmj[rwgid];
					std::complex<double> val(0.0, 0.0);
					for (int tt = 0; tt < tN_k1; ++tt) {
						for (int pp = 0; pp < pN_k1; ++pp) {
							val += ProcessMLFMM::lexpKpDot(B[tt * pN_k1 + pp], V[tt * pN_k1 + pp]);
						}
					}
					val *= (k_ * eta_ / (4.0 * Pi)) * (k_ / (4.0 * Pi));

					const int near = static_cast<int>(Z_near[rwgid].size());
					for (int j = 0; j < near; ++j) {
						val += x[Z_near_id[rwgid][j]] * Z_near[rwgid][j];
					}
					w[rwgid] = val;
				}
			}
			return;
		}
		else {
			// ===== PMCHWT matrix-vector product =====
			// Unknown ordering:
			//   x[0:N)     = \eta_0 * J coefficients
			//   x[N:2*N)   = M coefficients
			//
			// Equation ordering:
			//   w[0:N)     = electric-current testing block
			//   w[N:2*N)   = magnetic-current testing block
			std::fill_n(w, n, std::complex<double>{});
			const int N = row;
			const int maxlvl = maxLevel_;
			const int finestIdx = maxlvl - 2;

			const std::complex<double> etai = wave.etai();

			const std::complex<double> const1 = wave.k1() * wave.k1() / (16.0 * Pi * Pi);
			const std::complex<double> const2 = wave.k2() * wave.k2() / (16.0 * Pi * Pi);

			ProcessMLFMM::clearSmBm(Sm_J1, Bm_J1);
			ProcessMLFMM::clearSmBm(Sm_M1, Bm_M1);
			ProcessMLFMM::clearSmBm(Sm_J2, Bm_J2);
			ProcessMLFMM::clearSmBm(Sm_M2, Bm_M2);

			// ---- Pass 1: k1, J �?L1(J)、K1(J) ----
			ProcessMLFMM::mexp(Sm_J1, octreeNodes_[maxlvl], Vsmi, kp_lvl_k1[0], x, 0, maxlvl);
			ProcessMLFMM::m2m(Sm_J1, octreeNodes_, kp_lvl_k1, interpol_k1, maxlvl, levelSpan, wave.k1());
			ProcessMLFMM::m2l(Sm_J1, Bm_J1, octreeNodes_, TF, kp_lvl_k1, WGL_k1, WGL_phi_k1, phi_level_k1, maxlvl, levelSpan);
			ProcessMLFMM::l2l(Bm_J1, octreeNodes_, kp_lvl_k1, phi_level_k1, interpol_k1, maxlvl, levelSpan, wave.k1());

			// ---- Pass 2: k1, M �?K1(M)、L1(M) ----
			ProcessMLFMM::mexp(Sm_M1, octreeNodes_[maxlvl], Vsmi, kp_lvl_k1[0], x, N, maxlvl);
			ProcessMLFMM::m2m(Sm_M1, octreeNodes_, kp_lvl_k1, interpol_k1, maxlvl, levelSpan, wave.k1());
			ProcessMLFMM::m2l(Sm_M1, Bm_M1, octreeNodes_, TF, kp_lvl_k1, WGL_k1, WGL_phi_k1, phi_level_k1, maxlvl, levelSpan);
			ProcessMLFMM::l2l(Bm_M1, octreeNodes_, kp_lvl_k1, phi_level_k1, interpol_k1, maxlvl, levelSpan, wave.k1());

			// ---- Pass 3: k2, J �?L2(J)、K2(J) ----
			ProcessMLFMM::mexp(Sm_J2, octreeNodes_[maxlvl], Vsmi2, kp_lvl_k2[0], x, 0, maxlvl);
			ProcessMLFMM::m2m(Sm_J2, octreeNodes_, kp_lvl_k2, interpol_k2, maxlvl, levelSpan, wave.k2());
			ProcessMLFMM::m2l(Sm_J2, Bm_J2, octreeNodes_, TF2, kp_lvl_k2, WGL_k2, WGL_phi_k2, phi_level_k2, maxlvl, levelSpan);
			ProcessMLFMM::l2l(Bm_J2, octreeNodes_, kp_lvl_k2, phi_level_k2, interpol_k2, maxlvl, levelSpan, wave.k2());

			// ---- Pass 4: k2, M �?K2(M)、L2(M) ----
			ProcessMLFMM::mexp(Sm_M2, octreeNodes_[maxlvl], Vsmi2, kp_lvl_k2[0], x, N, maxlvl);
			ProcessMLFMM::m2m(Sm_M2, octreeNodes_, kp_lvl_k2, interpol_k2, maxlvl, levelSpan, wave.k2());
			ProcessMLFMM::m2l(Sm_M2, Bm_M2, octreeNodes_, TF2, kp_lvl_k2, WGL_k2, WGL_phi_k2, phi_level_k2, maxlvl, levelSpan);
			ProcessMLFMM::l2l(Bm_M2, octreeNodes_, kp_lvl_k2, phi_level_k2, interpol_k2, maxlvl, levelSpan, wave.k2());

			//---- far field ----
			auto integrateL = [](const std::vector<Complex3D>& V,
				const std::vector<Complex3D>& B) -> std::complex<double> {
					std::complex<double> val(0.0, 0.0);
					const int K = static_cast<int>(V.size());
					for (int idx = 0; idx < K; ++idx) {
						val += dot(V[idx], B[idx]);
					}
					return val;
				};

			auto integrateK = [](const std::vector<Complex3D>& V,
				const std::vector<Complex3D>& B,
				const std::vector<kp_Point>& kp) -> std::complex<double> {
					std::complex<double> val(0.0, 0.0);
					const int K = static_cast<int>(V.size());
					for (int idx = 0; idx < K; ++idx) {
						const double khat[3] = { -kp[idx].x, -kp[idx].y, -kp[idx].z };

						Complex3D kCrossV;
						cross(kCrossV, khat, V[idx]);

						val += dot(kCrossV, B[idx]);
					}
					return val;
				};

			// ---- far field: finest-level disaggregation ----
			const int finestN = static_cast<int>(octreeNodes_[maxlvl].size());

#pragma omp parallel for schedule(dynamic)
			for (int nodeIdx = 0; nodeIdx < finestN; ++nodeIdx) {
				OCTree::Node* nd = octreeNodes_[maxlvl][nodeIdx];

				const auto& BJ1 = Bm_J1[finestIdx][nodeIdx];
				const auto& BM1 = Bm_M1[finestIdx][nodeIdx];
				const auto& BJ2 = Bm_J2[finestIdx][nodeIdx];
				const auto& BM2 = Bm_M2[finestIdx][nodeIdx];

				for (int ri = 0; ri < static_cast<int>(nd->rwgIndices.size()); ++ri) {
					const int rwgid = nd->rwgIndices[ri]->rwgid;

					const auto& V1 = Vfmj[rwgid];
					const auto& V2 = Vfmj2[rwgid];

					const auto L1J = integrateL(V1, BJ1);
					const auto K1J = integrateK(V1, BJ1, kp_lvl_k1[0]);
					const auto K1M = integrateK(V1, BM1, kp_lvl_k1[0]);
					const auto L1M = integrateL(V1, BM1);

					const auto L2J = integrateL(V2, BJ2);
					const auto K2J = integrateK(V2, BJ2, kp_lvl_k2[0]);
					const auto K2M = integrateK(V2, BM2, kp_lvl_k2[0]);
					const auto L2M = integrateL(V2, BM2);

					w[rwgid] += const1 * L1J;
					w[rwgid] += -const1 * K1M;

					w[N + rwgid] += const1 * K1J;
					w[N + rwgid] += const1 * L1M;

					w[rwgid] += const2 * etai * L2J;
					w[rwgid] += -const2 * K2M;

					w[N + rwgid] += const2 * K2J;
					w[N + rwgid] += const2 * L2M / etai;
				}
			}

			// ---- near field ----
#pragma omp parallel for schedule(dynamic)
			for (int nodeIdx = 0; nodeIdx < finestN; ++nodeIdx) {
				OCTree::Node* nd = octreeNodes_[maxlvl][nodeIdx];
				for (int ri = 0; ri < static_cast<int>(nd->rwgIndices.size()); ++ri) {
					int rwgid = nd->rwgIndices[ri]->rwgid;
					for (int j = 0; j < static_cast<int>(Z_near[rwgid].size()); ++j) {
						w[rwgid] += x[Z_near_id[rwgid][j]] * Z_near[rwgid][j];
					}
					for (int j = 0; j < static_cast<int>(Z_near[N + rwgid].size()); ++j) {
						w[N + rwgid] += x[Z_near_id[N + rwgid][j]] * Z_near[N + rwgid][j];
					}
				}
			}
			return;
		}
		};
	using Complex = std::complex<double>;
	std::cout << "Matrix solver: " << (matrixSolverType_ == 0 ? "GMRES" : "CGS") << " (MLFMM)\n";
    if (nearIlut_) {
        if (integralEquType_ != static_cast<int>(IntegralEquation::CFIE) ||
            matrixSolverType_ != 0 || calderon_ || n != row)
            throw std::logic_error("Near ILUT requires CFIE + GMRES with n=row");
        if (stats) ++stats->ilutUses;
        solveRightILUTGMRES(n, x, rhs, itr_max, mr, tol_abs, tol_rel,
            *nearIlut_, ax, true, totals, !context.owner, stats);
        return;
    }
	const auto solve = [&](const auto& product, const Complex* b, double absTol, double relTol) {
		if (matrixSolverType_ == 0)
			return MGMRES::mgmres(n, x, b, itr_max, mr, absTol, relTol, product, true, totals, !context.owner);
		return MCGS::CGS::solve(n, x, b, itr_max, relTol, product);
		};

	if (!calderon_) {
		const bool converged = solve(ax, rhs, tol_abs, tol_rel);
		if (!converged) rhsTimer.fail();
		if (requireConvergence) {
			if (!converged) throw std::runtime_error("Krylov solver did not converge (MLFMM)");
			std::vector<Complex> product(n);
			ax(n, x, product.data());
			const double residual = SolverVectorOps::residual_norm(n, rhs, product.data(), product.data());
			const double rhsNorm = SolverVectorOps::norm2(n, rhs);
			const double bound = std::max(tol_abs, tol_rel * rhsNorm);
			if (!std::isfinite(rhsNorm) || !(residual <= bound)) {
				if (stats) ++stats->physicalCheckFailures;
				throw std::runtime_error("Original MLFMA residual exceeds tolerance");
			}
		}
		else if (!converged) {
			std::cerr << "Krylov solver did not converge (MLFMM)\n";
		}
		return;
	}

	std::vector<Complex> bLeft(n), raw(n);
	auto& cp = *calderon_;
	cp.apply(rhs, bLeft.data());
	const auto leftProduct = [&](int dim, const Complex* in, Complex* out) {
		ax(dim, in, raw.data());
		cp.apply(raw.data(), out);
		};
	const bool leftConverged = solve(leftProduct, bLeft.data(), 0.0, 0.1 * tol_rel);
	ax(n, x, raw.data());
	const double residual = SolverVectorOps::residual_norm(n, rhs, raw.data(), raw.data());
	const double bound = std::max(tol_abs, tol_rel * SolverVectorOps::norm2(n, rhs));
	const auto flags = std::cout.flags();
	std::cout << "Calderon: transformed converged=" << leftConverged << std::scientific
		<< ", original MLFMA residual=" << residual
		<< ", physical tolerance=" << bound << '\n';
	std::cout.flags(flags);
	if (!(residual <= bound)) {
		if (stats) ++stats->physicalCheckFailures;
		throw std::runtime_error("Calderon: original PMCHWT residual exceeds tolerance");
	}
}

void runGeometryMLFMAMoving(const RCSExportConfig& cfg, int matrixSolver,
	std::vector<Point>& points, std::vector<FaceElement>& faces, std::vector<RWGBase>& rwgs,
	const gaussPoints& gausspoint, double E0, const EMSource& wave, bool bothPolarizations,
	std::ostream* hOutput, std::ostream* vOutput)
{
	using Clock = std::chrono::steady_clock;
	using Seconds = std::chrono::duration<double>;
	using Complex = std::complex<double>;
	namespace fs = std::filesystem;
	if ((hOutput == nullptr) != (vOutput == nullptr))
		throw std::invalid_argument("Geometry Moving requires both external H and V output streams");
	const bool borrowedOutputs = hOutput != nullptr;
	if (borrowedOutputs && !bothPolarizations)
		throw std::invalid_argument("External Geometry Moving output requires both polarizations");

	const auto sharedStatistics = cfg.statistics.owner
		? cfg.statistics.owner->child(cfg.statistics, Stats::ScopeKind::Shared,
			"shared", Stats::modeName(cfg)) : Stats::Context{};
	Stats::ScopedStageTimer movingTimer(sharedStatistics, Stats::Stage::GeometryMovingWall);
	RCSExportConfig solverCfg = cfg;
	solverCfg.statistics = sharedStatistics;
	const auto taskStart = Clock::now();
	const auto states = MovingTarget::readMovingPathFile(cfg.movingPathFile);
	const auto observations = MovingTarget::computeGeometryObservations(
		states, cfg.radarThetaDeg, cfg.radarPhiDeg, cfg.radarRangeM);
	if (cfg.useMovingNasFrames && (!cfg.movingNasFrameSequence ||
		cfg.movingNasFrameSequence->files.size() != states.size())) {
		throw std::invalid_argument("Geometry Moving NAS frame count must match the moving path");
	}
	const auto nearest = std::min_element(observations.begin(), observations.end(),
		[](const auto& lhs, const auto& rhs) { return lhs.range < rhs.range; });
	std::cout << "Geometry Moving: " << states.size() << " frames, minimum radar range = "
		<< nearest->range << " m\n";

	const double* firstPosition = states.front().position;
	const std::array<double, 3> origin{ firstPosition[0], firstPosition[1], firstPosition[2] };
	std::optional<MovingTarget::GeometryPose> referencePose;
	if (!cfg.useMovingNasFrames) referencePose.emplace(points, faces, rwgs);
	const std::array<Polarization, 2> polarizations{
		bothPolarizations ? Polarization::H : cfg.polWave, Polarization::V
	};
	const std::size_t polCount = bothPolarizations ? 2 : 1;
	std::array<Stats::Context, 2> polStatistics{};
	for (std::size_t pol = 0; pol < polCount; ++pol) {
		if (sharedStatistics.owner)
			polStatistics[pol] = sharedStatistics.owner->child(sharedStatistics,
				Stats::ScopeKind::Solver, polarizations[pol] == Polarization::V ? "V" : "H");
		if (auto* record = Stats::record(polStatistics[pol])) {
			record->solverIsGmres = matrixSolver == 0;
			record->ilutEnabled = cfg.useNearILUT;
		}
	}
	std::array<std::ofstream, 2> files;
	std::array<std::ostream*, 2> outputs{hOutput, vOutput};
	std::array<fs::path, 2> finalPaths, partialPaths;
	RCSExportConfig outputCfg = cfg;
	outputCfg.setFixedTimeStamp(cfg.getTimeStamp());
	for (std::size_t pol = 0; pol < polCount; ++pol) {
		if (!borrowedOutputs) {
			outputCfg.polWave = polarizations[pol];
			finalPaths[pol] = outputCfg.buildFilePath("_GEOMETRY_MOVING");
			partialPaths[pol] = outputCfg.buildFilePath("_GEOMETRY_MOVING", "part");
			if (cfg.useMovingNasFrames) {
				for (const auto& path : {finalPaths[pol], partialPaths[pol]}) {
					if (fs::exists(path))
						throw std::runtime_error("Geometry Moving output already exists: " + path.string());
				}
			}
		}
	}
	for (std::size_t pol = 0; pol < polCount; ++pol) {
		if (!borrowedOutputs) {
			outputCfg.polWave = polarizations[pol];
			files[pol] = outputCfg.openFile("_GEOMETRY_MOVING", "part");
			outputs[pol] = &files[pol];
		}
		outputs[pol]->exceptions(std::ios::badbit | std::ios::failbit);
		outputs[pol]->imbue(std::locale::classic());
		if (!borrowedOutputs) RCSUtils::writeGeometryMovingHeader(*outputs[pol]);
	}

	std::vector<Complex> farField;
	for (std::size_t frame = 0; frame < states.size(); ++frame) {
		const auto& state = states[frame];
		const auto& observation = observations[frame];
		const std::string& frameNas = cfg.useMovingNasFrames
			? cfg.movingNasFrameSequence->files[frame] : cfg.nasPath;
		if (auto* record = Stats::record(sharedStatistics)) ++record->frames;
		char activePolarization = '\0';
		try {
			const auto assemblyStart = Clock::now();
			Stats::ScopedStageTimer assemblyTimer(sharedStatistics, Stats::Stage::GeometryFrameAssembly);
			std::vector<Point> framePoints;
			std::vector<FaceElement> frameFaces;
			std::vector<RWGBase> frameRwgs;
			if (cfg.useMovingNasFrames) {
				MeshReadReport meshReport;
				if (readNasData(frameNas, framePoints, frameFaces, meshReport) != 0)
					throw std::runtime_error("Failed to read NAS mesh");
				RWGOptions options;
				options.requireClosedSurface = cfg.integralEqu != IntegralEquation::EFIE;
				RWGGenerationReport report;
				if (!RWGGenerator::GenerateRWG(frameFaces, framePoints, frameRwgs, options, report))
					throw std::runtime_error("RWG generation failed: " + report.error);
			}
			else {
				referencePose->apply(state, origin, points, faces, rwgs);
			}
			const auto& activeRwgs = cfg.useMovingNasFrames ? frameRwgs : rwgs;
			OCTree octree(activeRwgs, wave.wavelength(), frameNas, sharedStatistics);
			MLFMM solver(solverCfg, matrixSolver, octree.octreeNodes_, octree.octreeNodesDRvec_,
				activeRwgs, octree.maxLevel_, gausspoint, E0, wave, nullptr, MLFMM::RunMode::AssembleOnly);
			assemblyTimer.stop();
			std::cout << "Geometry Moving frame " << frame << ", t = " << state.time_s << " s";
			if (cfg.useMovingNasFrames) std::cout << ", NAS = " << frameNas;
			if (!sharedStatistics.owner)
				std::cout << ", assembly = " << Seconds(Clock::now() - assemblyStart).count() << " s";
			std::cout << '\n';

			std::vector<Complex> current(activeRwgs.size());
			double kInc[3]{ -observation.direction[0], -observation.direction[1], -observation.direction[2] };
			// The translated mesh already contributes its two-way plane-wave phase.
			const Complex phase = std::polar(1.0, -2.0 * wave.k1_real() * observation.phaseCorrectionDistance);
			for (std::size_t pol = 0; pol < polCount; ++pol) {
				Stats::ScopeTimer txTimer(polStatistics[pol]);
				const bool vertical = polarizations[pol] == Polarization::V;
				const char polName = activePolarization = vertical ? 'V' : 'H';
				const auto& electric = vertical ? observation.vertical : observation.horizontal;
				double eInc[3]{ electric[0], electric[1], electric[2] };
				double hInc[3];
				::cross(hInc, kInc, eInc);
				if (cfg.integralEqu == IntegralEquation::EFIE)
					RHS::computeV_E(activeRwgs, gausspoint, wave.k1(), kInc, eInc, solver.Vm);
				else
					RHS::computeV_C(activeRwgs, gausspoint, wave.k1(), kInc, eInc, hInc, solver.cfieAlpha_, solver.Vm);

				std::fill(current.begin(), current.end(), Complex{});
				const auto solveStart = Clock::now();
				solver.matrix_solver(solver.row, current.data(), solver.Vm.data(), solver.row,
					50, 1.0e-8, 1.0e-4, true, polStatistics[pol]);
				if (!sharedStatistics.owner)
					std::cout << "  TX " << polName << ", solve = "
						<< Seconds(Clock::now() - solveStart).count() << " s\n";
				else std::cout << "  TX " << polName << " solve completed.\n";
				RCSUtils::calculateRCS(solver, current.data(), farField,
					wave.k1(), wave.eta1(), observation.direction);
				const auto value = RCSUtils::projectRCSGridValue(
					farField, observation.vertical, observation.horizontal);
				const Complex echoV = value.E_v * phase;
				const Complex echoH = value.E_h * phase;
				if (!std::isfinite(std::norm(echoV) + std::norm(echoH)))
					throw std::runtime_error("Non-finite scattered field");

				RCSUtils::writeGeometryMovingRow(*outputs[pol], frame, state.time_s, wave.freq(),
					observation, value, echoV, echoH);
			}
		}
		catch (const std::exception& error) {
			std::ostringstream context;
			context << "Geometry Moving file frame " << (frame + 1) << ", idx " << frame << " at t = "
				<< std::setprecision(std::numeric_limits<double>::max_digits10) << state.time_s
				<< " s, frequency " << wave.freq() << " Hz, NAS " << frameNas;
			if (activePolarization != '\0') context << ", TX " << activePolarization;
			context << ": " << error.what();
			throw std::runtime_error(context.str());
		}
	}

	if (!borrowedOutputs) {
		for (std::size_t pol = 0; pol < polCount; ++pol) files[pol].close();
		for (std::size_t pol = 0; pol < polCount; ++pol) {
			fs::rename(partialPaths[pol], finalPaths[pol]);
			std::cout << "Geometry Moving output: " << finalPaths[pol].string() << '\n';
		}
	}
	movingTimer.stop();
	if (!sharedStatistics.owner)
		std::cout << "Geometry Moving total = " << Seconds(Clock::now() - taskStart).count() << " s\n";
}

void MLFMM::mlfmm_Dual_Pec_Efie(const RCSExportConfig& cfg)
{
	auto computeV = [](MLFMM& solver, double kInc[3], double eInc[3], double hInc[3]) {
		(void)hInc;
		RHS::computeV_E(solver.rwgs, solver.gausspoint,
			solver.wave.k1(), kInc, eInc, solver.Vm);
		};
	RCSUtils::computeDualStatic(*this, cfg, computeV);
}

void MLFMM::mlfmm_Mono_Pec_Efie(const RCSExportConfig& cfg)
{
	auto computeV = [](MLFMM& solver, double kInc[3], double eInc[3], double hInc[3]) {
		(void)hInc;
		RHS::computeV_E(solver.rwgs, solver.gausspoint,
			solver.wave.k1(), kInc, eInc, solver.Vm);
		};
	auto computeVEntry = [](MLFMM& solver, double kInc[3], double eInc[3], double hInc[3], int rwgid) {
		(void)hInc;
		return RHS::computeV_E_entry(
			solver.rwgs, solver.gausspoint, solver.wave.k1(),
			kInc, eInc, rwgid);
		};
	if (cfg.useAccurateMLFMAMoving) {
		RCSUtils::computeMonoStatic_Accurate_Moving(*this, cfg, computeV);
	}
	else if (cfg.useACARHSMoving) {
		RCSUtils::computeMonoStatic_ACARHS_Moving(*this, cfg, computeV, computeVEntry);
	}
	else if (cfg.useFSBMLFMAMoving) {
		RCSUtils::computeMonoStatic_FSB_Moving(*this, cfg, computeV, cfg.fsbRho);
	}
	else {
		RCSUtils::computeMonoStatic(*this, cfg, computeV);
	}
}

void MLFMM::mlfmm_Dual_Pec_Cfie(const RCSExportConfig& cfg)
{
	auto computeV = [](MLFMM& solver, double kInc[3], double eInc[3], double hInc[3]) {
		RHS::computeV_C(solver.rwgs, solver.gausspoint,
			solver.wave.k1(), kInc, eInc, hInc, solver.cfieAlpha_, solver.Vm);
		};
	RCSUtils::computeDualStatic(*this, cfg, computeV);
}

void MLFMM::mlfmm_Mono_Pec_Cfie(const RCSExportConfig& cfg)
{
	auto computeV = [this](MLFMM& solver, double kInc[3], double eInc[3], double hInc[3]) {
		RHS::computeV_C(solver.rwgs, solver.gausspoint,
			solver.wave.k1(), kInc, eInc, hInc, solver.cfieAlpha_, solver.Vm);
		};
	auto computeVEntry = [](MLFMM& solver, double kInc[3], double eInc[3], double hInc[3], int rwgid) {
		return RHS::computeV_C_entry(
			solver.rwgs, solver.gausspoint, solver.wave.k1(),
			kInc, eInc, hInc, solver.cfieAlpha_, rwgid);
		};
	if (cfg.useAccurateMLFMAMoving) {
		RCSUtils::computeMonoStatic_Accurate_Moving(*this, cfg, computeV);
	}
	else if (cfg.useACARHSMoving) {
		RCSUtils::computeMonoStatic_ACARHS_Moving(*this, cfg, computeV, computeVEntry);
	}
	else if (cfg.useFSBMLFMAMoving) {
		RCSUtils::computeMonoStatic_FSB_Moving(*this, cfg, computeV, cfg.fsbRho);
	}
	else if (cfg.useFSBMono) {
		RCSUtils::computeMonoStatic_FSB(*this, cfg, computeV, cfg.fsbRho);
	}
	else {
		RCSUtils::computeMonoStatic(*this, cfg, computeV);
	}
}

void MLFMM::mlfmm_Dual_Die_Pmchwt(const RCSExportConfig& cfg) {
	auto computeV = [](MLFMM& solver, double kInc[3], double eInc[3], double hInc[3]) {
		RHS::computeV_PMCHWT(solver.rwgs, solver.gausspoint,
			solver.wave.k1(), kInc, eInc, hInc, solver.Vm);
		};
	RCSUtils::computeDualStatic_PMCHWT(*this, cfg, computeV);
}

void MLFMM::mlfmm_Mono_Die_Pmchwt(const RCSExportConfig& cfg)
{
	auto computeV = [](MLFMM& solver, double kInc[3], double eInc[3], double hInc[3]) {
		RHS::computeV_PMCHWT(solver.rwgs, solver.gausspoint,
			solver.wave.k1(), kInc, eInc, hInc, solver.Vm);
		};
	if (cfg.useFSBMono) {
		RCSUtils::computeMonoStatic_FSB(*this, cfg, computeV, cfg.fsbRho);
	}
	else {
		RCSUtils::computeMonoStatic_PMCHWT(*this, cfg, computeV);
	}
}
