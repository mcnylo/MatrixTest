#pragma once

#include <math.h>
#include <memory>
#include <iostream>

template<typename T>
class Vec4
{
private:
	T x;
	T y;
	T z;
	T w;

public:
	Vec4();
	Vec4(T x, T y, T z, T w);
	Vec4(T scalar);

	T get_x() const;
	T get_y() const;
	T get_z() const;
	T get_w() const;
	void set_x(T new_x);
	void set_y(T new_y);
	void set_z(T new_z);
	void set_w(T new_w);

	void print_vector();

	double length() const;
	double length_squared() const;
	double distance(Vec4<double>* b_vector) const;
	double dot_product(Vec4<double>* vector);
	std::unique_ptr<Vec4<double>> normalize();
	std::unique_ptr<Vec4<double>> lerp(Vec4<double>* vector, double weight);
};

// ============================================================================================

template <typename T>
Vec4<T>::Vec4()
{
	x = 0.0;
	y = 0.0;
	z = 0.0;
	w = 0.0;
}

template <typename T>
Vec4<T>::Vec4(T x, T y, T z, T w)
{
	this->x = static_cast<double>(x);
	this->y = static_cast<double>(y);
	this->z = static_cast<double>(z);
	this->w = static_cast<double>(w);
}

template <typename T>
Vec4<T>::Vec4(T scalar)
{
	x = static_cast<double>(scalar);
	y = static_cast<double>(scalar);
	z = static_cast<double>(scalar);
	w = static_cast<double>(scalar);
}

// ================================================================================================

template <typename T>
T Vec4<T>::get_x() const
{
	return x;
}

template <typename T>
T Vec4<T>::get_y() const
{
	return y;
}

template <typename T>
T Vec4<T>::get_z() const
{
	return z;
}

template <typename T>
T Vec4<T>::get_w() const
{
	return w;
}

template <typename T>
void Vec4<T>::set_x(T new_x)
{
	this->x = static_cast<double>(new_x);
}

template <typename T>
void Vec4<T>::set_y(T new_y)
{
	this->y = static_cast<double>(new_y);
}

template <typename T>
void Vec4<T>::set_z(T new_z)
{
	this->z = static_cast<double>(new_z);
}

template <typename T>
void Vec4<T>::set_w(T new_w)
{
	this->w = static_cast<double>(new_w);
}

template <typename T>
void Vec4<T>::print_vector()
{
	std::cout << x << ", " << y << ", " << z << ", " << w << "\n";
}

template <typename T>
Vec4<T> operator+(const Vec4<double>& other)
{
	return Vec4<double>(this.x + other.get_x(), this.y + other.get_y(), this.z + other.get_z(), this.w + other.get_z());
}

template <typename T>
Vec4<T> operator-(const Vec4<double>& other)
{
	return Vec4<double>(this.x - other.get_x(), this.y - other.get_y(), this.z - other.get_z(), this.w - other.get_z());
}

template <typename T>
double Vec4<T>::length() const
{
	return sqrt((x * x) + (y * y) + (z * z) + (w * w));
}

template <typename T>
double Vec4<T>::length_squared() const
{
	return length() * length();
}

template <typename T>
double Vec4<T>::distance(Vec4<double>* b_vector) const
{
	auto x_squared = (b_vector->get_x() - this->x) * (b_vector->get_x() - this->x);
	auto y_squared = (b_vector->get_y() - this->y) * (b_vector->get_y() - this->y);
	auto z_squared = (b_vector->get_z() - this->z) * (b_vector->get_z() - this->z);
	auto w_squared = (b_vector->get_w() - this->w) * (b_vector->get_w() - this->w);

	return sqrt(x_squared + y_squared + z_squared + w_squared);
}

template <typename T>
double Vec4<T>::dot_product(Vec4<double>* vector)
{
	auto x_product = x * vector->get_x();
	auto y_product = y * vector->get_y();
	auto z_product = z * vector->get_z();
	auto w_product = w * vector->get_z();

	return x_product + y_product + z_product + w_product;
}

template <typename T>
std::unique_ptr<Vec4<double>> Vec4<T>::normalize()
{
	double magnitude = length();

	double new_x = x / magnitude;
	double new_y = y / magnitude;
	double new_z = z / magnitude;
	double new_w = w / magnitude;

	return std::make_unique<Vec4<double>>(new_x, new_y, new_z, new_w);
}

template <typename T>
std::unique_ptr<Vec4<double>> Vec4<T>::lerp(Vec4<double>* vector, double weight)
{
	if (weight == 0)
	{
		return std::make_unique<Vec4<double>>(x, y, z, w);
	}
	else if (weight == 1)
	{
		return std::make_unique<Vec4<double>>(vector->get_x(), vector->get_y(), vector->get_z(), vector->get_w());
	}

	auto a_vector_x = (1 - weight) * x;
	auto a_vector_y = (1 - weight) * y;
	auto a_vector_z = (1 - weight) * z;
	auto a_vector_w = (1 - weight) * w;

	auto b_vector_x = weight * vector->get_x();
	auto b_vector_y = weight * vector->get_y();
	auto b_vector_z = weight * vector->get_z();
	auto b_vector_w = weight * vector->get_w();

	auto result_x = a_vector_x + b_vector_x;
	auto result_y = a_vector_y + b_vector_y;
	auto result_z = a_vector_z + b_vector_z;
	auto result_w = a_vector_w + b_vector_w;

	return std::make_unique<Vec4<double>>(result_x, result_y, result_z, result_w);
}