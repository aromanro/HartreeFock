#pragma once

#include <unsupported/Eigen/CXX11/Tensor>

#include <eigen/eigen>

// will need specialization for types different than eigen matrices!

template <typename ValueType, int maxRetained = 6, int firstEstimate = 5> class DIISStorage
{
public:
	std::list<ValueType> errors;
	std::list<ValueType> values;

	void Clear()
	{
		errors.clear();
		values.clear();
	}

	// returns true if there is enough data to estimate the next value
	bool AddValueAndError(const ValueType& value, const ValueType& error, bool extendHistory = false)
	{
		errors.push_back(error);
		values.push_back(value);
		const size_t limit = extendHistory ? 2 * maxRetained : maxRetained;
		while (errors.size() > limit)
		{
			errors.pop_front();
			values.pop_front();
		}

		return errors.size() >= firstEstimate;
	}
};


template <typename ValueType, int maxRetained = 6, int firstEstimate = 5, bool limitExtrapolation = false> class DIIS : public DIISStorage<ValueType, maxRetained, firstEstimate>
{
public:
	double Estimate(ValueType &value, bool normalizeErrors = false) const
	{
		const size_t nrMatrices = DIISStorage<ValueType, maxRetained, firstEstimate>::errors.size();
		const size_t nrMatricesPlus1 = nrMatrices + 1;
	
		Eigen::MatrixXd B(Eigen::MatrixXd::Zero(nrMatricesPlus1, nrMatricesPlus1));

		double lastErrorEst = 0;

		const size_t nrMatricesMinus1 = nrMatrices - 1;
		const size_t nrMatricesMinus2 = nrMatricesMinus1 - 1;
		auto errorIter1 = DIISStorage<ValueType, maxRetained, firstEstimate>::errors.cbegin();
		for (size_t i = 0; i < nrMatrices; ++i)
		{
			auto errorIter2 = DIISStorage<ValueType, maxRetained, firstEstimate>::errors.cbegin();
			for (size_t j = 0; j < i; ++j)
			{
				B(i, j) = B(j, i) = (*errorIter1).cwiseProduct(*errorIter2).sum();

				++errorIter2;
			}

			B(i, i) = (*errorIter1).cwiseProduct(*errorIter1).sum();

			if (i == nrMatricesMinus1 || i == nrMatricesMinus2) lastErrorEst += B(i, i);

			B(nrMatrices, i) = B(i, nrMatrices) = 1;

			++errorIter1;
		}

		lastErrorEst = sqrt(lastErrorEst);

		// Near convergence the error Gram matrix can be many orders of
		// magnitude smaller than the unit constraint in the augmented system.
		// One common scale preserves the minimizing coefficients.
		if (normalizeErrors)
		{
			auto gram = B.topLeftCorner(nrMatrices, nrMatrices);
			const double scale = gram.diagonal().maxCoeff();
			if (scale > 0.) gram /= scale;
		}

		// Solve the system of linear equations

		Eigen::VectorXd CDIIS(Eigen::VectorXd::Zero(nrMatricesPlus1));
		CDIIS(nrMatrices) = 1;

		CDIIS = B.colPivHouseholderQr().solve(CDIIS);

		if (limitExtrapolation)
		{
			// see the referred article for this: "Accelerating the convergence of the coupled-cluster approach: The use of the DIIS method" Gustavo E.Scuseria, Timothy J.Lee, Henry F.Schaefer

			ValueType errorVectorExtrapolated = ValueType::Zero(DIISStorage<ValueType, maxRetained, firstEstimate>::errors.back().rows(), DIISStorage<ValueType, maxRetained, firstEstimate>::errors.back().cols());
			auto iterErr = DIISStorage<ValueType, maxRetained, firstEstimate>::errors.cbegin();
			for (size_t i = 0; i < nrMatrices; ++i, ++iterErr)
				errorVectorExtrapolated += CDIIS(i) * *iterErr;

			const double errorExtrNorm = errorVectorExtrapolated.cwiseProduct(errorVectorExtrapolated).sum();
			if (errorExtrNorm > 1E-5)
				return lastErrorEst;
		}

		// compute the new value
		value = ValueType::Zero(value.rows(), value.cols());

		auto iter = DIISStorage<ValueType, maxRetained, firstEstimate>::values.cbegin();
		for (size_t i = 0; i < nrMatrices; ++i, ++iter)
			value += CDIIS(i) * *iter;

		return lastErrorEst;
	}
};

template<int maxRetained, int firstEstimate, bool limitExtrapolation> class DIIS<Eigen::Tensor<double, 4>, maxRetained, firstEstimate, limitExtrapolation> : public DIISStorage<Eigen::Tensor<double, 4>, maxRetained, firstEstimate>
{
public:
	double Estimate(Eigen::Tensor<double, 4>& value) const
	{
		const size_t nrMatrices = DIISStorage<Eigen::Tensor<double, 4>, maxRetained, firstEstimate>::errors.size();
		const size_t nrMatricesPlus1 = nrMatrices + 1;
		Eigen::MatrixXd B(Eigen::MatrixXd::Zero(nrMatricesPlus1, nrMatricesPlus1));

		double lastErrorEst = 0;
		const size_t nrMatricesMinus1 = nrMatrices - 1;
		const size_t nrMatricesMinus2 = nrMatricesMinus1 - 1;
		auto errorIter1 = DIISStorage<Eigen::Tensor<double, 4>, maxRetained, firstEstimate>::errors.cbegin();
		for (size_t i = 0; i < nrMatrices; ++i)
		{
			auto errorIter2 = DIISStorage<Eigen::Tensor<double, 4>, maxRetained, firstEstimate>::errors.cbegin();

			for (size_t j = 0; j < i; ++j)
			{
				B(i, j) = B(j, i) = (*errorIter1 * *errorIter2).sum();

				++errorIter2;
			}

			B(i, i) = (*errorIter1 * *errorIter1).sum();

			if (i == nrMatricesMinus1 || i == nrMatricesMinus2) lastErrorEst += B(i, i);

			B(nrMatrices, i) = B(i, nrMatrices) = 1;

			++errorIter1;
		}

		lastErrorEst = sqrt(lastErrorEst);

		// Solve the system of linear equations

		Eigen::VectorXd CDIIS(Eigen::VectorXd::Zero(nrMatricesPlus1));
		CDIIS(nrMatrices) = 1;

		CDIIS = B.colPivHouseholderQr().solve(CDIIS);

		if (limitExtrapolation)
		{
			// see the referred article for this: "Accelerating the convergence of the coupled-cluster approach: The use of the DIIS method" Gustavo E.Scuseria, Timothy J.Lee, Henry F.Schaefer

			Eigen::Tensor<double, 4> errorVectorExtrapolated(DIISStorage<Eigen::Tensor<double, 4>, maxRetained, firstEstimate>::errors.back().dimensions());
			errorVectorExtrapolated.setZero();
			std::list<Eigen::Tensor<double, 4>>::const_iterator iterErr = DIISStorage<Eigen::Tensor<double, 4>, maxRetained, firstEstimate>::errors.cbegin();
			for (size_t i = 0; i < nrMatrices; ++i, ++iterErr)
				errorVectorExtrapolated += CDIIS(i) * *iterErr;

			const double derrorExtrNorm = (errorVectorExtrapolated * errorVectorExtrapolated).sum();
			if (derrorExtrNorm > 1E-5)
				return lastErrorEst;
		}

		// compute the new value

		value.setZero();

		auto iter = DIISStorage<Eigen::Tensor<double, 4>, maxRetained, firstEstimate>::values.cbegin();
		for (size_t i = 0; i < nrMatrices; ++i, ++iter)
			value += CDIIS(i) * *iter;

		return lastErrorEst;
	}
};

