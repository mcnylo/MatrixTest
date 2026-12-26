#include "../include/Mat4.h"
#include <iostream>
#include <memory>
#include <iomanip>
#include <cmath>
#include <numbers>

Mat4::Mat4(std::unique_ptr<Vec4<double>>& x, std::unique_ptr<Vec4<double>>& y, std::unique_ptr<Vec4<double>>& z, std::unique_ptr<Vec4<double>>& w)
	: x_axis(std::move(x)), y_axis(std::move(y)), z_axis(std::move(z)), w_axis(std::move(w))
{
}

Vec4<double>* Mat4::get_x_axis() const
{
	return x_axis.get();
}

Vec4<double>* Mat4::get_y_axis() const
{
	return y_axis.get();
}

Vec4<double>* Mat4::get_z_axis() const
{
	return z_axis.get();
}

Vec4<double>* Mat4::get_w_axis() const
{
	return w_axis.get();
}

void Mat4::set_x_axis(const Vec4<double>& new_x_axis)
{
	*x_axis = new_x_axis;
}

void Mat4::set_y_axis(const Vec4<double>& new_y_axis)
{
	*y_axis = new_y_axis;
}

void Mat4::set_z_axis(const Vec4<double>& new_z_axis)
{
	*z_axis = new_z_axis;
}

void Mat4::set_w_axis(const Vec4<double>& new_w_axis)
{
	*w_axis = new_w_axis;
}

void Mat4::set_transformation(std::unique_ptr<Mat4>& transformed_matrix)
{
	set_x_axis(*transformed_matrix->get_x_axis());
	set_y_axis(*transformed_matrix->get_y_axis());
	set_z_axis(*transformed_matrix->get_z_axis());
	set_w_axis(*transformed_matrix->get_w_axis());
}

void Mat4::print_matrix()
{
	std::cout << "\nCURRENT MATRIX\n";
	std::cout << "--------------\n";

	std::cout << std::left;

	std::cout << std::setw(15) << x_axis.get()->get_x()
		<< std::setw(15) << x_axis.get()->get_y()
		<< std::setw(15) << x_axis.get()->get_z()
		<< std::setw(15) << x_axis.get()->get_w()
		<< "\n";

	std::cout << std::setw(15) << y_axis.get()->get_x()
		<< std::setw(15) << y_axis.get()->get_y()
		<< std::setw(15) << y_axis.get()->get_z()
		<< std::setw(15) << y_axis.get()->get_w()
		<< "\n";

	std::cout << std::setw(15) << z_axis.get()->get_x()
		<< std::setw(15) << z_axis.get()->get_y()
		<< std::setw(15) << z_axis.get()->get_z()
		<< std::setw(15) << z_axis.get()->get_w()
		<< "\n";

	std::cout << std::setw(15) << w_axis.get()->get_x()
		<< std::setw(15) << w_axis.get()->get_y()
		<< std::setw(15) << w_axis.get()->get_z()
		<< std::setw(15) << w_axis.get()->get_w()
		<< "\n";
}

std::unique_ptr<Mat4> Mat4::transpose()
{
	auto curr_x = x_axis.get();
	auto curr_y = y_axis.get();
	auto curr_z = z_axis.get();
	auto curr_w = w_axis.get();

	auto new_x_axis = std::make_unique<Vec4<double>>(curr_x->get_x(), curr_y->get_x(), curr_z->get_x(), curr_w->get_x());
	auto new_y_axis = std::make_unique<Vec4<double>>(curr_x->get_y(), curr_y->get_y(), curr_z->get_y(), curr_w->get_y());
	auto new_z_axis = std::make_unique<Vec4<double>>(curr_x->get_z(), curr_y->get_z(), curr_z->get_z(), curr_w->get_z());
	auto new_w_axis = std::make_unique<Vec4<double>>(curr_x->get_w(), curr_y->get_w(), curr_z->get_w(), curr_w->get_w());

	return std::make_unique<Mat4>(new_x_axis, new_y_axis, new_z_axis, new_w_axis);
}

double Mat4::determinant()
{
	auto curr_x = x_axis.get();
	auto curr_y = y_axis.get();
	auto curr_z = z_axis.get();
	auto curr_w = w_axis.get();

	auto det11 = curr_y->get_y() * ((curr_z->get_z() * curr_w->get_w()) - (curr_z->get_w() * curr_w->get_z()))
		+ curr_y->get_z() * ((curr_z->get_w() * curr_w->get_y()) - (curr_z->get_y() * curr_w->get_w()))
		+ curr_y->get_w() * ((curr_z->get_y() * curr_w->get_z()) - (curr_z->get_z() * curr_w->get_y()));

	auto det12 = curr_y->get_x() * ((curr_z->get_z() * curr_w->get_w()) - (curr_z->get_w() * curr_w->get_z()))
		+ curr_y->get_z() * ((curr_z->get_w() * curr_w->get_x()) - (curr_z->get_x() * curr_w->get_w()))
		+ curr_y->get_w() * ((curr_z->get_x() * curr_w->get_z()) - (curr_z->get_z() * curr_w->get_x()));
	
	auto det13 = curr_y->get_x() * ((curr_z->get_y() * curr_w->get_w()) - (curr_z->get_w() * curr_w->get_y()))
		+ curr_y->get_y() * ((curr_z->get_w() * curr_w->get_x()) - (curr_z->get_x() * curr_w->get_w()))
		+ curr_y->get_w() * ((curr_z->get_x() * curr_w->get_y()) - (curr_z->get_y() * curr_w->get_x()));

	auto det14 = curr_y->get_x() * ((curr_z->get_y() * curr_w->get_z()) - (curr_z->get_z() * curr_w->get_y()))
		+ curr_y->get_y() * ((curr_z->get_z() * curr_w->get_x()) - (curr_z->get_x() * curr_w->get_z()))
		+ curr_y->get_z() * ((curr_z->get_x() * curr_w->get_y()) - (curr_z->get_y() * curr_w->get_x()));

	return (curr_x->get_x() * det11) - (curr_x->get_y() * det12) + (curr_x->get_z() * det13) - (curr_x->get_w() * det14);
}

double Mat4::minor(int row, int column)
{
	const Vec4<double>* vec_one = nullptr;
	const Vec4<double>* vec_two = nullptr;
	const Vec4<double>* vec_three = nullptr;

	double one_one = 0;
	double one_two = 0;
	double one_three = 0;

	double two_one = 0;
	double two_two = 0;
	double two_three = 0;

	double three_one = 0;
	double three_two = 0;
	double three_three = 0;

	switch (row)
	{
	case 1:
		vec_one = y_axis.get();
		vec_two = z_axis.get();
		vec_three = w_axis.get();
		break;

	case 2:
		vec_one = x_axis.get();
		vec_two = z_axis.get();
		vec_three = w_axis.get();
		break;

	case 3:
		vec_one = x_axis.get();
		vec_two = y_axis.get();
		vec_three = w_axis.get();
		break;

	case 4:
		vec_one = x_axis.get();
		vec_two = y_axis.get();
		vec_three = z_axis.get();
		break;

	default:
		return 0;
	}

	switch (column)
	{
	case 1:
		one_one = vec_one->get_y();
		one_two = vec_one->get_z();
		one_three = vec_one->get_w();

		two_one = vec_two->get_y();
		two_two = vec_two->get_z();
		two_three = vec_two->get_w();

		three_one = vec_three->get_y();
		three_two = vec_three->get_z();
		three_three = vec_three->get_w();
		break;

	case 2:
		one_one = vec_one->get_x();
		one_two = vec_one->get_z();
		one_three = vec_one->get_w();

		two_one = vec_two->get_x();
		two_two = vec_two->get_z();
		two_three = vec_two->get_w();

		three_one = vec_three->get_x();
		three_two = vec_three->get_z();
		three_three = vec_three->get_w();
		break;

	case 3:
		one_one = vec_one->get_x();
		one_two = vec_one->get_y();
		one_three = vec_one->get_w();

		two_one = vec_two->get_x();
		two_two = vec_two->get_y();
		two_three = vec_two->get_w();

		three_one = vec_three->get_x();
		three_two = vec_three->get_y();
		three_three = vec_three->get_w();
		break;

	case 4:
		one_one = vec_one->get_x();
		one_two = vec_one->get_y();
		one_three = vec_one->get_z();

		two_one = vec_two->get_x();
		two_two = vec_two->get_y();
		two_three = vec_two->get_z();

		three_one = vec_three->get_x();
		three_two = vec_three->get_y();
		three_three = vec_three->get_z();
		break;

	default:
		return 0;
	}

	return one_one * (two_two * three_three - two_three * three_two)
		- one_two * (two_one * three_three - two_three * three_one)
		+ one_three * (two_one * three_two - two_two * three_one);
}

double Mat4::cofactor(int row, int column)
{
	return pow(-1, (row + column)) * minor(row, column);
}

std::unique_ptr<Mat4> Mat4::cofactor_matrix()
{
	auto new_x_axis = std::make_unique<Vec4<double>>(this->cofactor(1, 1), this->cofactor(1, 2), this->cofactor(1, 3), this->cofactor(1, 4));
	auto new_y_axis = std::make_unique<Vec4<double>>(this->cofactor(2, 1), this->cofactor(2, 2), this->cofactor(2, 3), this->cofactor(2, 4));
	auto new_z_axis = std::make_unique<Vec4<double>>(this->cofactor(3, 1), this->cofactor(3, 2), this->cofactor(3, 3), this->cofactor(3, 4));
	auto new_w_axis = std::make_unique<Vec4<double>>(this->cofactor(4, 1), this->cofactor(4, 2), this->cofactor(4, 3), this->cofactor(4, 4));

	return std::make_unique<Mat4>(new_x_axis, new_y_axis, new_z_axis, new_w_axis);
}

std::unique_ptr<Mat4> Mat4::inverse()
{
	double det = determinant();

	if (det == 0)
	{
		return nullptr;
	}

	auto cofactor_mat = cofactor_matrix();
	auto transposed_cofactor_mat = cofactor_mat->transpose();

	auto new_x_axis = std::make_unique<Vec4<double>>(
		transposed_cofactor_mat->get_x_axis()->get_x() / det, 
		transposed_cofactor_mat->get_x_axis()->get_y() / det, 
		transposed_cofactor_mat->get_x_axis()->get_z() / det,
		transposed_cofactor_mat->get_x_axis()->get_w() / det
	);

	auto new_y_axis = std::make_unique<Vec4<double>>(
		transposed_cofactor_mat->get_y_axis()->get_x() / det, 
		transposed_cofactor_mat->get_y_axis()->get_y() / det, 
		transposed_cofactor_mat->get_y_axis()->get_z() / det,
		transposed_cofactor_mat->get_y_axis()->get_w() / det
	);

	auto new_z_axis = std::make_unique<Vec4<double>>(
		transposed_cofactor_mat->get_z_axis()->get_x() / det, 
		transposed_cofactor_mat->get_z_axis()->get_y() / det, 
		transposed_cofactor_mat->get_z_axis()->get_z() / det,
		transposed_cofactor_mat->get_z_axis()->get_w() / det
	);

	auto new_w_axis = std::make_unique<Vec4<double>>(
		transposed_cofactor_mat->get_w_axis()->get_x() / det,
		transposed_cofactor_mat->get_w_axis()->get_y() / det,
		transposed_cofactor_mat->get_w_axis()->get_z() / det,
		transposed_cofactor_mat->get_w_axis()->get_w() / det
	);

	return std::make_unique<Mat4>(new_x_axis, new_y_axis, new_z_axis, new_w_axis);
}

std::unique_ptr<Mat4> Mat4::multiply(const Mat4& other)
{
	auto new_x_axis = std::make_unique<Vec4<double>>(
		(x_axis->get_x() * other.get_x_axis()->get_x()) + (x_axis->get_y() * other.get_y_axis()->get_x()) + (x_axis->get_z() * other.get_z_axis()->get_x()) + (x_axis->get_w() * other.get_w_axis()->get_x()),
		(x_axis->get_x() * other.get_x_axis()->get_y()) + (x_axis->get_y() * other.get_y_axis()->get_y()) + (x_axis->get_z() * other.get_z_axis()->get_y()) + (x_axis->get_w() * other.get_w_axis()->get_y()),
		(x_axis->get_x() * other.get_x_axis()->get_z()) + (x_axis->get_y() * other.get_y_axis()->get_z()) + (x_axis->get_z() * other.get_z_axis()->get_z()) + (x_axis->get_w() * other.get_w_axis()->get_z()),
		(x_axis->get_x() * other.get_x_axis()->get_w()) + (x_axis->get_y() * other.get_y_axis()->get_w()) + (x_axis->get_z() * other.get_z_axis()->get_w()) + (x_axis->get_w() * other.get_w_axis()->get_w())
	);

	auto new_y_axis = std::make_unique<Vec4<double>>(
		(y_axis->get_x() * other.get_x_axis()->get_x()) + (y_axis->get_y() * other.get_y_axis()->get_x()) + (y_axis->get_z() * other.get_z_axis()->get_x()) + (y_axis->get_w() * other.get_w_axis()->get_x()),
		(y_axis->get_x() * other.get_x_axis()->get_y()) + (y_axis->get_y() * other.get_y_axis()->get_y()) + (y_axis->get_z() * other.get_z_axis()->get_y()) + (y_axis->get_w() * other.get_w_axis()->get_y()),
		(y_axis->get_x() * other.get_x_axis()->get_z()) + (y_axis->get_y() * other.get_y_axis()->get_z()) + (y_axis->get_z() * other.get_z_axis()->get_z()) + (y_axis->get_w() * other.get_w_axis()->get_z()),
		(y_axis->get_x() * other.get_x_axis()->get_w()) + (y_axis->get_y() * other.get_y_axis()->get_w()) + (y_axis->get_z() * other.get_z_axis()->get_w()) + (y_axis->get_w() * other.get_w_axis()->get_w())
	);

	auto new_z_axis = std::make_unique<Vec4<double>>(
		(z_axis->get_x() * other.get_x_axis()->get_x()) + (z_axis->get_y() * other.get_y_axis()->get_x()) + (z_axis->get_z() * other.get_z_axis()->get_x()) + (z_axis->get_w() * other.get_w_axis()->get_x()),
		(z_axis->get_x() * other.get_x_axis()->get_y()) + (z_axis->get_y() * other.get_y_axis()->get_y()) + (z_axis->get_z() * other.get_z_axis()->get_y()) + (z_axis->get_w() * other.get_w_axis()->get_y()),
		(z_axis->get_x() * other.get_x_axis()->get_z()) + (z_axis->get_y() * other.get_y_axis()->get_z()) + (z_axis->get_z() * other.get_z_axis()->get_z()) + (z_axis->get_w() * other.get_w_axis()->get_z()),
		(z_axis->get_x() * other.get_x_axis()->get_w()) + (z_axis->get_y() * other.get_y_axis()->get_w()) + (z_axis->get_z() * other.get_z_axis()->get_w()) + (z_axis->get_w() * other.get_w_axis()->get_w())
	);

	auto new_w_axis = std::make_unique<Vec4<double>>(
		(w_axis->get_x() * other.get_x_axis()->get_x()) + (w_axis->get_y() * other.get_y_axis()->get_x()) + (w_axis->get_z() * other.get_z_axis()->get_x()) + (w_axis->get_w() * other.get_w_axis()->get_x()),
		(w_axis->get_x() * other.get_x_axis()->get_y()) + (w_axis->get_y() * other.get_y_axis()->get_y()) + (w_axis->get_z() * other.get_z_axis()->get_y()) + (w_axis->get_w() * other.get_w_axis()->get_y()),
		(w_axis->get_x() * other.get_x_axis()->get_z()) + (w_axis->get_y() * other.get_y_axis()->get_z()) + (w_axis->get_z() * other.get_z_axis()->get_z()) + (w_axis->get_w() * other.get_w_axis()->get_z()),
		(w_axis->get_x() * other.get_x_axis()->get_w()) + (w_axis->get_y() * other.get_y_axis()->get_w()) + (w_axis->get_z() * other.get_z_axis()->get_w()) + (w_axis->get_w() * other.get_w_axis()->get_w())
	);

	return std::make_unique<Mat4>(new_x_axis, new_y_axis, new_z_axis, new_w_axis);
}

std::unique_ptr<Vec4<double>> Mat4::multiply_vector(std::unique_ptr<Vec4<double>>& vector)
{
	auto x = vector->get_x();
	auto y = vector->get_y();
	auto z = vector->get_z();
	auto w = vector->get_w();

	auto new_x = x * x_axis->get_x() + y * y_axis->get_x() + z * z_axis->get_x() + w * w_axis->get_x();
	auto new_y = x * x_axis->get_y() + y * y_axis->get_y() + z * z_axis->get_y() + w * w_axis->get_y();
	auto new_z = x * x_axis->get_z() + y * y_axis->get_z() + z * z_axis->get_z() + w * w_axis->get_z();
	auto new_w = x * x_axis->get_w() + y * y_axis->get_w() + z * z_axis->get_w() + w * w_axis->get_w();

	return std::make_unique<Vec4<double>>(new_x, new_y, new_z, new_w);
}

// All linear transformations are LOCAL

void Mat4::scale(double scale_x, double scale_y, double scale_z)
{
	auto curr_x = get_x_axis();
	auto curr_y = get_y_axis();
	auto curr_z = get_z_axis();

	auto scaled_x_axis = std::make_unique<Vec4<double>>(curr_x->get_x() * scale_x, curr_x->get_y() * scale_x, curr_x->get_z() * scale_x, curr_x->get_w());
	auto scaled_y_axis = std::make_unique<Vec4<double>>(curr_y->get_x() * scale_y, curr_y->get_y() * scale_y, curr_y->get_z() * scale_y, curr_y->get_w());
	auto scaled_z_axis = std::make_unique<Vec4<double>>(curr_z->get_x() * scale_z, curr_z->get_y() * scale_z, curr_z->get_z() * scale_z, curr_z->get_w());

	set_x_axis(*scaled_x_axis);
	set_y_axis(*scaled_y_axis);
	set_z_axis(*scaled_z_axis);
}

void Mat4::scale_along_axis(std::unique_ptr<Vec4<double>>& axis, double scale_factor)
{
	auto n = axis->normalize();

	auto scaled_x_axis = std::make_unique<Vec4<double>>(
		1 + (scale_factor - 1) * (n->get_x() * n->get_x()),
		(scale_factor - 1) * n->get_x() * n->get_y(),
		(scale_factor - 1) * n->get_x() * n->get_z(),
		0.0
	);
	auto scaled_y_axis = std::make_unique<Vec4<double>>(
		(scale_factor - 1) * n->get_x() * n->get_y(),
		1 + (scale_factor - 1) * (n->get_y() * n->get_y()),
		(scale_factor - 1) * n->get_y() * n->get_z(),
		0.0
	);
	auto scaled_z_axis = std::make_unique<Vec4<double>>(
		(scale_factor - 1) * n->get_x() * n->get_z(),
		(scale_factor - 1) * n->get_y() * n->get_z(),
		1 + (scale_factor - 1) * (n->get_z() * n->get_z()),
		0.0
	);
	auto w_axis = std::make_unique<Vec4<double>>(0.0, 0.0, 0.0, 1.0);

	auto scale_matrix = std::make_unique<Mat4>(scaled_x_axis, scaled_y_axis, scaled_z_axis, w_axis);

	auto transformed_matrix = scale_matrix->multiply(*this);

	set_transformation(transformed_matrix);
}

void Mat4::rotate_x(double angle)
{
	double cosine = std::cos(angle * std::numbers::pi / 180);
	double sine = std::sin(angle * std::numbers::pi / 180);

	auto rotated_x_axis = std::make_unique<Vec4<double>>(1.0, 0.0, 0.0, 0.0);
	auto rotated_y_axis = std::make_unique<Vec4<double>>(0.0, cosine, sine, 0.0);
	auto rotated_z_axis = std::make_unique<Vec4<double>>(0.0, -sine, cosine, 0.0);
	auto w_axis = std::make_unique<Vec4<double>>(0.0, 0.0, 0.0, 1.0);

	auto rotate_matrix = std::make_unique<Mat4>(rotated_x_axis, rotated_y_axis, rotated_z_axis, w_axis);

	auto transformed_matrix = rotate_matrix->multiply(*this);

	set_transformation(transformed_matrix);
}

void Mat4::rotate_y(double angle)
{
	double cosine = std::cos(angle * std::numbers::pi / 180);
	double sine = std::sin(angle * std::numbers::pi / 180);

	auto rotated_x_axis = std::make_unique<Vec4<double>>(cosine, 0.0, -sine, 0.0);
	auto rotated_y_axis = std::make_unique<Vec4<double>>(0.0, 1.0, 0.0, 0.0);
	auto rotated_z_axis = std::make_unique<Vec4<double>>(sine, 0.0, cosine, 0.0);
	auto w_axis = std::make_unique<Vec4<double>>(0.0, 0.0, 0.0, 1.0);

	auto rotate_matrix = std::make_unique<Mat4>(rotated_x_axis, rotated_y_axis, rotated_z_axis, w_axis);

	auto transformed_matrix = rotate_matrix->multiply(*this);

	set_transformation(transformed_matrix);
}

void Mat4::rotate_z(double angle)
{
	double cosine = std::cos(angle * std::numbers::pi / 180);
	double sine = std::sin(angle * std::numbers::pi / 180);

	auto rotated_x_axis = std::make_unique<Vec4<double>>(cosine, sine, 0.0, 0.0);
	auto rotated_y_axis = std::make_unique<Vec4<double>>(-sine, cosine, 0.0, 0.0);
	auto rotated_z_axis = std::make_unique<Vec4<double>>(0.0, 0.0, 1.0, 0.0);
	auto w_axis = std::make_unique<Vec4<double>>(0.0, 0.0, 0.0, 1.0);

	auto rotate_matrix = std::make_unique<Mat4>(rotated_x_axis, rotated_y_axis, rotated_z_axis, w_axis);

	auto transformed_matrix = rotate_matrix->multiply(*this);

	set_transformation(transformed_matrix);
}

void Mat4::rotate_arbitrary(std::unique_ptr<Vec4<double>>& axis, double angle)
{
	double cosine = std::cos(angle * std::numbers::pi / 180);
	double sine = std::sin(angle * std::numbers::pi / 180);

	auto n = axis->normalize();

	auto rotated_x_axis = std::make_unique<Vec4<double>>(
		(n->get_x() * n->get_x()) * (1 - cosine) + cosine,
		n->get_x() * n->get_y() * (1 - cosine) + n->get_z() * sine,
		n->get_x() * n->get_z() * (1 - cosine) - n->get_y() * sine,
		0.0
	);

	auto rotated_y_axis = std::make_unique<Vec4<double>>(
		n->get_x() * n->get_y() * (1 - cosine) - n->get_z() * sine,
		(n->get_y() * n->get_y()) * (1 - cosine) + cosine,
		n->get_y() * n->get_z() * (1 - cosine) + n->get_x() * sine,
		0.0
	);

	auto rotated_z_axis = std::make_unique<Vec4<double>>(
		n->get_x() * n->get_z() * (1 - cosine) + n->get_y() * sine,
		n->get_y() * n->get_z() * (1 - cosine) - n->get_x() * sine,
		(n->get_z() * n->get_z()) * (1 - cosine) + cosine,
		0.0
	);

	auto w_axis = std::make_unique<Vec4<double>>(0.0, 0.0, 0.0, 1.0);

	auto rotate_matrix = std::make_unique<Mat4>(rotated_x_axis, rotated_y_axis, rotated_z_axis, w_axis);

	auto transformed_matrix = rotate_matrix->multiply(*this);

	set_transformation(transformed_matrix);
}

// Translation will allow choice between LOCAL and WORLD

void Mat4::translate(std::unique_ptr<Vec4<double>>& axis, enum Space coordinate_space)
{
	auto new_x = std::make_unique<Vec4<double>>(1.0, 0.0, 0.0, 0.0);
	auto new_y = std::make_unique<Vec4<double>>(0.0, 1.0, 0.0, 0.0);
	auto new_z = std::make_unique<Vec4<double>>(0.0, 0.0, 1.0, 0.0);
	auto translation = std::make_unique<Vec4<double>>(axis->get_x(), axis->get_y(), axis->get_z(), axis->get_w());

	auto translation_matrix = std::make_unique<Mat4>(new_x, new_y, new_z, translation);

	std::unique_ptr<Mat4> matrix = nullptr;

	if (coordinate_space == Space::LOCAL)
	{
		matrix = translation_matrix->multiply(*this);
	}
	else
	{
		matrix = this->multiply(*translation_matrix);
	}

	auto translated_result = matrix->get_w_axis();

	set_w_axis(*translated_result);
}

// All projections are WORLD

std::unique_ptr<Mat4> Mat4::orthogonal_project_xy()
{
	auto projected_x = std::make_unique<Vec4<double>>(1.0, 0.0, 0.0, 0.0);
	auto projected_y = std::make_unique<Vec4<double>>(0.0, 1.0, 0.0, 0.0);
	auto projected_z = std::make_unique<Vec4<double>>(0.0, 0.0, 0.0, 0.0);
	auto w_axis = std::make_unique<Vec4<double>>(0.0, 0.0, 0.0, 1.0);

	auto matrix = std::make_unique<Mat4>(projected_x, projected_y, projected_z, w_axis);

	return this->multiply(*matrix);
}

std::unique_ptr<Mat4> Mat4::orthogonal_project_xz()
{
	auto projected_x = std::make_unique<Vec4<double>>(1.0, 0.0, 0.0, 0.0);
	auto projected_y = std::make_unique<Vec4<double>>(0.0, 0.0, 0.0, 0.0);
	auto projected_z = std::make_unique<Vec4<double>>(0.0, 0.0, 1.0, 0.0);
	auto w_axis = std::make_unique<Vec4<double>>(0.0, 0.0, 0.0, 1.0);

	auto matrix = std::make_unique<Mat4>(projected_x, projected_y, projected_z, w_axis);

	return this->multiply(*matrix);
}

std::unique_ptr<Mat4> Mat4::orthogonal_project_yz()
{
	auto projected_x = std::make_unique<Vec4<double>>(0.0, 0.0, 0.0, 0.0);
	auto projected_y = std::make_unique<Vec4<double>>(0.0, 1.0, 0.0, 0.0);
	auto projected_z = std::make_unique<Vec4<double>>(0.0, 0.0, 1.0, 0.0);
	auto w_axis = std::make_unique<Vec4<double>>(0.0, 0.0, 0.0, 1.0);

	auto matrix = std::make_unique<Mat4>(projected_x, projected_y, projected_z, w_axis);

	return this->multiply(*matrix);
}

std::unique_ptr<Mat4> Mat4::orthogonal_project_arbitrary(std::unique_ptr<Vec4<double>>& plane)
{
	auto n = plane->normalize();

	auto projected_x = std::make_unique<Vec4<double>>(
		1 - (n->get_x() * n->get_x()),
		-(n->get_x()) * n->get_y(),
		-(n->get_x()) * n->get_z(),
		0.0
	);

	auto projected_y = std::make_unique<Vec4<double>>(
		-(n->get_x()) * n->get_y(),
		1 - (n->get_y() * n->get_y()),
		-(n->get_y()) * n->get_z(),
		0.0
	);

	auto projected_z = std::make_unique<Vec4<double>>(
		-(n->get_x()) * n->get_z(),
		-(n->get_y()) * n->get_z(),
		1 - (n->get_z() * n->get_z()),
		0.0
	);

	auto w_axis = std::make_unique<Vec4<double>>(0.0, 0.0, 0.0, 1.0);

	auto matrix = std::make_unique<Mat4>(projected_x, projected_y, projected_z, w_axis);

	return this->multiply(*matrix);
}

std::unique_ptr<Mat4> Mat4::perspective_project(double distance)
{
	auto projected_x = std::make_unique<Vec4<double>>(1.0, 0.0, 0.0, 0.0);
	auto projected_y = std::make_unique<Vec4<double>>(0.0, 1.0, 0.0, 0.0);
	auto projected_z = std::make_unique<Vec4<double>>(0.0, 0.0, 1.0, (1.0 / distance));
	auto w_axis = std::make_unique<Vec4<double>>(0.0, 0.0, 0.0, 0.0);

	auto matrix = std::make_unique<Mat4>(projected_x, projected_y, projected_z, w_axis);

	return this->multiply(*matrix);
}