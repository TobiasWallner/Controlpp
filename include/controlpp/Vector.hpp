#pragma once

#include <algorithm>
#include <cstddef>
#include <initializer_list>
#include <iterator>
#include <ranges>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include <Eigen/Core>

#include "Storage.hpp"

namespace controlpp
{

/**
 * @brief Contiguous one-dimensional storage with an Eigen-compatible map API.
 *
 * Fixed-size integer storage uses all its declared slots. Bounded and dynamic storage
 * maintain a runtime size. `vector()` and `array()` return non-owning Eigen
 * maps over the active elements, so Eigen expressions can read and write the
 * wrapper's storage directly.
 *
 * @tparam T Coefficient type.
 * @tparam Storage A fixed-size integer capacity, Bounded tag, or Dynamic tag.
 */
template<class T, auto Storage = Dynamic>
class Vector
{
public:
    /// @brief Element type.
    using value_type = T;
    /// @brief Size and capacity type.
    using size_type = std::size_t;
    /// @brief Mutable iterator over active elements.
    using iterator = T*;
    /// @brief Immutable iterator over active elements.
    using const_iterator = const T*;
    /// @brief Mutable reverse iterator.
    using reverse_iterator = std::reverse_iterator<iterator>;
    /// @brief Immutable reverse iterator.
    using const_reverse_iterator = std::reverse_iterator<const_iterator>;

    /// @brief Dynamic-size Eigen vector expression type.
    using eigen_type = Eigen::Matrix<T, Eigen::Dynamic, 1>;
    /// @brief Mutable Eigen map over this vector's data.
    using map_type = Eigen::Map<eigen_type>;
    /// @brief Immutable Eigen map over this vector's data.
    using const_map_type = Eigen::Map<const eigen_type>;
    /// @brief Mutable Eigen array map over this vector's data.
    using array_type = Eigen::Array<T, Eigen::Dynamic, 1>;
    /// @brief Immutable Eigen array map over this vector's data.
    using const_array_type = Eigen::Array<T, Eigen::Dynamic, 1>;

private:
    using buffer_type = StorageBuffer<T, Storage>;
    static constexpr EStorageType storage_type =
        StorageTraits<Storage>::type;

    buffer_type buffer_;
    size_type size_ = 0;

    void initialize()
    {
        if constexpr (storage_type == EStorageType::Static)
        {
            size_ = buffer_.capacity();
        }
        else
        {
            size_ = 0;
        }
        buffer_.resize(size_);
    }

    void prepare_assignment(size_type count)
    {
        if constexpr (storage_type == EStorageType::Static)
        {
            if (count > capacity())
            {
                throw StorageOverflow(
                    "Controlpp: Static vector capacity exceeded");
            }

            buffer_.resize(count);
            size_ = capacity();
        }
        else
        {
            buffer_.resize(count);
            size_ = count;
        }
    }

public:
    /// @brief Constructs an empty dynamic/bounded vector or zero-filled static vector.
    Vector()
    {
        initialize();
    }

    /// @brief Constructs from an initializer list, zero-padding fixed storage.
    template<class U>
    requires std::convertible_to<U, T>
    Vector(std::initializer_list<U> values)
    {
        initialize();
        assign(values);
    }

    /// @brief Constructs from an Eigen vector expression.
    template<class Derived>
    Vector(const Eigen::MatrixBase<Derived>& expression)
    {
        initialize();
        assign(expression);
    }

    /// @brief Constructs from an Eigen array expression.
    template<class Derived>
    Vector(const Eigen::ArrayBase<Derived>& expression)
    {
        initialize();
        assign(expression);
    }

    /// @brief Assigns coefficients from a list.
    template<class U>
    requires std::convertible_to<U, T>
    Vector& operator=(std::initializer_list<U> values)
    {
        assign(values);
        return *this;
    }

    /// @brief Assigns coefficients from an Eigen vector or vector expression.
    template<class Derived>
    Vector& operator=(const Eigen::MatrixBase<Derived>& expression)
    {
        assign(expression);
        return *this;
    }

    /// @brief Assigns coefficients from an Eigen array expression.
    template<class Derived>
    Vector& operator=(const Eigen::ArrayBase<Derived>& expression)
    {
        assign(expression);
        return *this;
    }

    /// @brief Assigns values from an initializer list.
    template<class U>
    requires std::convertible_to<U, T>
    void assign(std::initializer_list<U> values)
    {
        assign(values.begin(), values.end());
    }

    /// @brief Assigns count values from a pointer.
    template<class U>
    requires std::convertible_to<U, T>
    void assign(const U* values, size_type count)
    {
        if (count != 0 && values == nullptr)
        {
            throw std::invalid_argument(
                "Controlpp: Cannot assign a non-empty vector from nullptr");
        }

        prepare_assignment(count);
        for (size_type i = 0; i < count; ++i)
        {
            (*this)[i] = static_cast<T>(values[i]);
        }
        for (size_type i = count; i < size_; ++i)
        {
            (*this)[i] = T{};
        }
    }

    /// @brief Assigns values from an iterator pair.
    template<class InputIterator>
    void assign(InputIterator first, InputIterator last)
    {
        const auto distance = std::distance(first, last);
        if (distance < 0)
        {
            throw std::invalid_argument(
                "Controlpp: Vector range has a negative distance");
        }

        const size_type count = static_cast<size_type>(distance);
        prepare_assignment(count);

        size_type index = 0;
        for (; first != last && index < size_; ++first, ++index)
        {
            (*this)[index] = static_cast<T>(*first);
        }
        for (; index < size_; ++index)
        {
            (*this)[index] = T{};
        }
    }

    /// @brief Assigns values from a C array.
    template<size_type Count>
    void assign(const T (&values)[Count])
    {
        assign(values, Count);
    }

    /// @brief Assigns a vector-shaped Eigen expression.
    template<class Derived>
    void assign(const Eigen::MatrixBase<Derived>& expression)
    {
        if (expression.rows() != 1 && expression.cols() != 1)
        {
            throw std::invalid_argument(
                "Controlpp: Vector assignment requires a row or column expression");
        }

        const auto evaluated =
            expression.derived().template cast<T>().eval();
        prepare_assignment(static_cast<size_type>(evaluated.size()));
        for (Eigen::Index i = 0; i < evaluated.size(); ++i)
        {
            (*this)[static_cast<size_type>(i)] =
                evaluated.coeff(i);
        }
    }

    /// @brief Assigns a vector-shaped Eigen array expression.
    template<class Derived>
    void assign(const Eigen::ArrayBase<Derived>& expression)
    {
        if (expression.rows() != 1 && expression.cols() != 1)
        {
            throw std::invalid_argument(
                "Controlpp: Vector assignment requires a row or column expression");
        }

        const auto evaluated =
            expression.derived().template cast<T>().eval();
        prepare_assignment(static_cast<size_type>(evaluated.size()));
        for (Eigen::Index i = 0; i < evaluated.size(); ++i)
        {
            (*this)[static_cast<size_type>(i)] =
                evaluated.coeff(i);
        }
    }

    /// @brief Returns the number of active coefficients.
    size_type size() const noexcept
    {
        return size_;
    }

    /// @brief Returns the currently available coefficient capacity.
    size_type capacity() const noexcept
    {
        return buffer_.capacity();
    }

    /// @brief Returns whether there are no active coefficients.
    bool empty() const noexcept
    {
        return size_ == 0;
    }

    /// @brief Checks whether count coefficients fit without exceeding capacity.
    bool fits(size_type count) const noexcept
    {
        return count <= capacity();
    }

    /// @brief Requests storage for at least count coefficients.
    void reserve(size_type count)
    {
        buffer_.reserve(count);
    }

    /// @brief Changes the active coefficient count; new values are zeroed.
    void resize(size_type count)
    {
        if constexpr (storage_type == EStorageType::Static)
        {
            if (count != capacity())
            {
                throw StorageOverflow(
                    "Controlpp: Static vector size cannot be changed");
            }
        }
        else
        {
            buffer_.resize(count);
            size_ = count;
        }
    }

    /// @brief Changes size and initializes newly added coefficients with value.
    void resize(size_type count, const T& value)
    {
        if constexpr (storage_type == EStorageType::Static)
        {
            if (count != capacity())
            {
                throw StorageOverflow(
                    "Controlpp: Static vector size cannot be changed");
            }
        }
        else
        {
            buffer_.resize(count, value);
            size_ = count;
        }
    }

    /// @brief Requests that excess dynamic capacity be released.
    void shrink_to_fit()
    {
        buffer_.shrink_to_fit();
    }

    /// @brief Removes all coefficients, retaining storage capacity where possible.
    void clear() noexcept
    {
        buffer_.clear();
        if constexpr (storage_type == EStorageType::Static)
        {
            size_ = capacity();
        }
        else
        {
            size_ = 0;
        }
    }

    /// @brief Sets every active coefficient to T{} without changing size.
    void set_zero() noexcept
    {
        std::fill(begin(), end(), T{});
    }

    /// @brief Eigen-style spelling of set_zero().
    void setZero() noexcept
    {
        set_zero();
    }

    /// @brief Returns a pointer to the first coefficient.
    T* data() noexcept
    {
        return buffer_.data();
    }

    /// @brief Returns a const pointer to the first coefficient.
    const T* data() const noexcept
    {
        return buffer_.data();
    }

    /// @brief Accesses a coefficient without bounds checking.
    T& operator[](size_type index) noexcept
    {
        return buffer_[index];
    }

    /// @brief Accesses a coefficient without bounds checking.
    const T& operator[](size_type index) const noexcept
    {
        return buffer_[index];
    }

    /// @brief Accesses a coefficient with bounds checking.
    T& at(size_type index)
    {
        if (index >= size_)
        {
            throw std::out_of_range("Controlpp: Vector index out of range");
        }
        return buffer_[index];
    }

    /// @brief Accesses a coefficient with bounds checking.
    const T& at(size_type index) const
    {
        if (index >= size_)
        {
            throw std::out_of_range("Controlpp: Vector index out of range");
        }
        return buffer_[index];
    }

    /// @brief Returns a mutable Eigen Map of the vector data.
    map_type vector()
    {
        return map_type(data(), static_cast<Eigen::Index>(size_));
    }

    /// @brief Returns an immutable Eigen Map of the vector data.
    const_map_type vector() const
    {
        return const_map_type(data(), static_cast<Eigen::Index>(size_));
    }

    /// @brief Returns a mutable Eigen Map of the coefficients as an array.
    Eigen::Map<array_type> array()
    {
        return Eigen::Map<array_type>(
            data(), static_cast<Eigen::Index>(size_));
    }

    /// @brief Returns an immutable Eigen Map of the coefficients as an array.
    Eigen::Map<const Eigen::Array<T, Eigen::Dynamic, 1>> array() const
    {
        return Eigen::Map<const Eigen::Array<T, Eigen::Dynamic, 1>>(
            data(), static_cast<Eigen::Index>(size_));
    }

    /// @brief Returns the first active coefficient.
    iterator begin() noexcept
    {
        return data();
    }

    /// @brief Returns the first active coefficient.
    const_iterator begin() const noexcept
    {
        return data();
    }

    /// @brief Returns the first active coefficient.
    const_iterator cbegin() const noexcept
    {
        return data();
    }

    /// @brief Returns one past the last active coefficient.
    iterator end() noexcept
    {
        return size_ == 0 ? begin() : begin() + size_;
    }

    /// @brief Returns one past the last active coefficient.
    const_iterator end() const noexcept
    {
        return size_ == 0 ? begin() : begin() + size_;
    }

    /// @brief Returns one past the last active coefficient.
    const_iterator cend() const noexcept
    {
        return size_ == 0 ? cbegin() : cbegin() + size_;
    }

    /// @brief Returns a mutable reverse iterator to the last coefficient.
    reverse_iterator rbegin() noexcept
    {
        return reverse_iterator(end());
    }

    /// @brief Returns a mutable reverse-iteration sentinel.
    reverse_iterator rend() noexcept
    {
        return reverse_iterator(begin());
    }

    /// @brief Returns an immutable reverse iterator to the last coefficient.
    const_reverse_iterator rbegin() const noexcept
    {
        return const_reverse_iterator(end());
    }

    /// @brief Returns an immutable reverse-iteration sentinel.
    const_reverse_iterator rend() const noexcept
    {
        return const_reverse_iterator(begin());
    }

    /// @brief Returns an immutable reverse iterator to the last coefficient.
    const_reverse_iterator crbegin() const noexcept
    {
        return const_reverse_iterator(cend());
    }

    /// @brief Returns an immutable reverse-iteration sentinel.
    const_reverse_iterator crend() const noexcept
    {
        return const_reverse_iterator(cbegin());
    }

    /// @brief Returns the sum of coefficients.
    T sum() const
    {
        return vector().sum();
    }

    /// @brief Returns the Euclidean norm.
    auto norm() const
    {
        return vector().norm();
    }

    /// @brief Returns the squared Euclidean norm.
    auto squaredNorm() const
    {
        return vector().squaredNorm();
    }

    /// @brief Adds a same-sized vector in place.
    Vector& operator+=(const Vector& rhs)
    {
        if (size_ != rhs.size_)
        {
            throw std::invalid_argument(
                "Controlpp: Vector addition requires matching sizes");
        }
        vector() += rhs.vector();
        return *this;
    }

    /// @brief Subtracts a same-sized vector in place.
    Vector& operator-=(const Vector& rhs)
    {
        if (size_ != rhs.size_)
        {
            throw std::invalid_argument(
                "Controlpp: Vector subtraction requires matching sizes");
        }
        vector() -= rhs.vector();
        return *this;
    }

    /// @brief Multiplies every coefficient by scalar.
    Vector& operator*=(const T& scalar)
    {
        vector() *= scalar;
        return *this;
    }

    /// @brief Divides every coefficient by scalar.
    Vector& operator/=(const T& scalar)
    {
        if (scalar == T{})
        {
            throw std::domain_error("Controlpp: Cannot divide vector by zero");
        }
        vector() /= scalar;
        return *this;
    }

    /// @brief Swaps storage with another vector of the same type.
    void swap(Vector& other) noexcept
    {
        using std::swap;
        swap(buffer_, other.buffer_);
        swap(size_, other.size_);
    }

    /// @brief Adds two same-sized vectors.
    friend Vector operator+(Vector lhs, const Vector& rhs)
    {
        lhs += rhs;
        return lhs;
    }

    /// @brief Subtracts two same-sized vectors.
    friend Vector operator-(Vector lhs, const Vector& rhs)
    {
        lhs -= rhs;
        return lhs;
    }

    /// @brief Negates all coefficients.
    friend Vector operator-(Vector value)
    {
        value.vector() *= static_cast<T>(-1);
        return value;
    }

    /// @brief Multiplies a vector by a scalar.
    friend Vector operator*(Vector value, const T& scalar)
    {
        value *= scalar;
        return value;
    }

    /// @brief Multiplies a vector by a scalar.
    friend Vector operator*(const T& scalar, Vector value)
    {
        value *= scalar;
        return value;
    }

    /// @brief Divides a vector by a scalar.
    friend Vector operator/(Vector value, const T& scalar)
    {
        value /= scalar;
        return value;
    }
};

/// @brief Dynamic-capacity vector.
template<class T>
using DynamicVector = Vector<T, Dynamic>;

/// @brief Fixed-length vector with Capacity coefficients.
template<class T, std::size_t Capacity>
using StaticVector = Vector<T, Capacity>;

/// @brief Runtime-sized vector with inline maximum capacity.
template<class T, std::size_t Capacity>
using BoundedVector = Vector<T, Bounded{Capacity}>;

} // namespace controlpp
