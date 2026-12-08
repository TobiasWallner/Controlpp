#pragma once

#include <array>
#include <concepts>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace controlpp
{

/**
 * @brief Identifies the allocation strategy used by a storage buffer.
 */
enum class EStorageType
{
    Static,
    Bounded,
    Dynamic
};

/**
 * @brief Declares fixed-size storage with `size` coefficient slots.
 *
 * A statically sized buffer always reports its full capacity as its size.
 * The size argument to `resize` is a validation request; it cannot change the
 * physical number of elements.
 */
struct Static
{
    std::size_t size;
};

/**
 * @brief Declares inline storage with a runtime size and fixed maximum capacity.
 */
struct Bounded
{
    std::size_t size;
};

/**
 * @brief Tag selecting dynamically allocated storage.
 */
struct Dynamic_t
{
};

/// @brief Selects dynamically allocated storage in template arguments.
inline constexpr Dynamic_t Dynamic;

/**
 * @brief Compile-time storage metadata for a coefficient type and policy.
 *
 * @tparam T Element type.
 * @tparam Storage Storage policy value, such as `Static{4}`, `Bounded{8}`,
 *         or `Dynamic`.
 */
template<class T, auto Storage>
struct StorageTraits;

/**
 * @brief Storage metadata for an explicitly-sized static policy.
 */
template<class T, Static Storage>
struct StorageTraits<T, Storage>
{
    static_assert(Storage.size > 0,
                  "Controlpp: Static storage must have positive capacity");

    static constexpr EStorageType type = EStorageType::Static;
    static constexpr std::size_t capacity = Storage.size;
};

/**
 * @brief Storage metadata for an integral static-capacity shorthand.
 */
template<class T, std::integral auto Capacity>
struct StorageTraits<T, Capacity>
{
    static_assert(Capacity > 0,
                  "Controlpp: Static storage must have positive capacity");

    static constexpr EStorageType type = EStorageType::Static;
    static constexpr std::size_t capacity =
        static_cast<std::size_t>(Capacity);
};

/**
 * @brief Storage metadata for bounded inline storage.
 */
template<class T, Bounded Storage>
struct StorageTraits<T, Storage>
{
    static_assert(Storage.size > 0,
                  "Controlpp: Bounded storage must have positive capacity");

    static constexpr EStorageType type = EStorageType::Bounded;
    static constexpr std::size_t capacity = Storage.size;
};

/**
 * @brief Storage metadata for dynamically allocated storage.
 */
template<class T, Dynamic_t Storage>
struct StorageTraits<T, Storage>
{
    static constexpr EStorageType type = EStorageType::Dynamic;
    static constexpr std::size_t capacity =
        std::numeric_limits<std::size_t>::max();
};

/**
 * @brief Exception thrown when a fixed or bounded capacity is exceeded.
 */
class StorageOverflow : public std::length_error
{
public:
    /// @brief Constructs the exception with a descriptive message.
    using std::length_error::length_error;
};

/**
 * @brief Storage backend selected by an element type and storage policy.
 *
 * This declaration is specialized for each supported storage policy. Buffers
 * provide contiguous data and vector-like size, capacity, resize, reserve,
 * clear, and indexed-access operations.
 *
 * @tparam T Element type.
 * @tparam Storage Compile-time storage policy.
 */
template<class T, auto Storage>
class StorageBuffer;

/**
 * @brief Fixed-capacity inline storage declared with `Static{N}`.
 *
 * The physical size and capacity are both N. `resize(n)` validates that n
 * fits and clears elements at indices n and above; it does not change size().
 */
template<class T, Static Storage>
class StorageBuffer<T, Storage>
{
public:
    /// @brief Number of inline elements.
    static constexpr std::size_t Capacity =
        StorageTraits<T, Storage>::capacity;

    /// @brief Underlying contiguous storage type.
    using array_type = std::array<T, Capacity>;

private:
    array_type data_{};

public:
    /// @brief Constructs a zero-initialized buffer.
    StorageBuffer()
    {
        data_.fill(T{});
    }

    /**
     * @brief Constructs a buffer and validates the requested usable length.
     * @param count Requested element count; must not exceed capacity.
     */
    explicit StorageBuffer(std::size_t count)
    {
        resize(count);
    }

    /// @brief Returns the fixed physical element count.
    std::size_t size() const noexcept
    {
        return Capacity;
    }

    /// @brief Returns the fixed number of inline element slots.
    std::size_t capacity() const noexcept
    {
        return Capacity;
    }

    /**
     * @brief Validates a requested length and clears the unused tail.
     * @param count Requested length.
     * @throws StorageOverflow if count exceeds capacity.
     */
    void resize(std::size_t count)
    {
        if (count > Capacity)
        {
            throw StorageOverflow(
                "Controlpp: Static storage capacity exceeded");
        }
        for (std::size_t i = count; i < Capacity; ++i)
        {
            data_[i] = T{};
        }
    }

    /**
     * @brief Validates a requested length and initializes newly requested
     *        values with `value`.
     *
     * Static buffers have no runtime size; values before count are retained
     * and the tail after count is reset to T{}.
     */
    void resize(std::size_t count, const T&)
    {
        resize(count);
    }

    /**
     * @brief Checks whether the requested capacity is supported.
     * @param count Requested capacity.
     * @throws StorageOverflow if count exceeds capacity.
     */
    void reserve(std::size_t count)
    {
        if (count > Capacity)
        {
            throw StorageOverflow(
                "Controlpp: Static storage capacity exceeded");
        }
    }

    /// @brief Resets all elements to T{} without releasing storage.
    void clear() noexcept
    {
        data_.fill(T{});
    }

    /// @brief Does nothing because static storage cannot release capacity.
    void shrink_to_fit() noexcept
    {
    }

    /// @brief Returns a pointer to the first element.
    T* data() noexcept
    {
        return data_.data();
    }

    /// @brief Returns a const pointer to the first element.
    const T* data() const noexcept
    {
        return data_.data();
    }

    /**
     * @brief Returns an element by index without bounds checking.
     * @param index Element index in [0, size()).
     */
    T& operator[](std::size_t index) noexcept
    {
        return data_[index];
    }

    /**
     * @brief Returns a const element by index without bounds checking.
     * @param index Element index in [0, size()).
     */
    const T& operator[](std::size_t index) const noexcept
    {
        return data_[index];
    }
};

/**
 * @brief Fixed-capacity inline storage selected by an integral capacity.
 *
 * This is the shorthand equivalent of `Static{Capacity}`.
 */
template<class T, std::integral auto CapacityValue>
class StorageBuffer<T, CapacityValue>
{
public:
    /// @brief Number of inline elements.
    static constexpr std::size_t Capacity =
        static_cast<std::size_t>(CapacityValue);

private:
    static_assert(CapacityValue > 0,
                  "Controlpp: Static storage must have positive capacity");
    std::array<T, Capacity> data_{};

public:
    /// @brief Constructs a zero-initialized buffer.
    StorageBuffer()
    {
        data_.fill(T{});
    }

    /// @brief Constructs a buffer and validates the requested usable length.
    explicit StorageBuffer(std::size_t count)
    {
        resize(count);
    }

    /// @brief Returns the fixed physical element count.
    std::size_t size() const noexcept
    {
        return Capacity;
    }

    /// @brief Returns the fixed number of inline element slots.
    std::size_t capacity() const noexcept
    {
        return Capacity;
    }

    /**
     * @brief Validates a requested length and clears the unused tail.
     * @throws StorageOverflow if count exceeds capacity.
     */
    void resize(std::size_t count)
    {
        if (count > Capacity)
        {
            throw StorageOverflow(
                "Controlpp: Static storage capacity exceeded");
        }
        for (std::size_t i = count; i < Capacity; ++i)
        {
            data_[i] = T{};
        }
    }

    /// @brief Validates a requested length; static storage has no runtime size.
    void resize(std::size_t count, const T&)
    {
        resize(count);
    }

    /**
     * @brief Checks whether the requested capacity is supported.
     * @throws StorageOverflow if count exceeds capacity.
     */
    void reserve(std::size_t count)
    {
        if (count > Capacity)
        {
            throw StorageOverflow(
                "Controlpp: Static storage capacity exceeded");
        }
    }

    /// @brief Resets all elements to T{} without releasing storage.
    void clear() noexcept
    {
        data_.fill(T{});
    }

    /// @brief Does nothing because static storage cannot release capacity.
    void shrink_to_fit() noexcept
    {
    }

    /// @brief Returns a pointer to the first element.
    T* data() noexcept
    {
        return data_.data();
    }

    /// @brief Returns a const pointer to the first element.
    const T* data() const noexcept
    {
        return data_.data();
    }

    /// @brief Returns an element by index without bounds checking.
    T& operator[](std::size_t index) noexcept
    {
        return data_[index];
    }

    /// @brief Returns a const element by index without bounds checking.
    const T& operator[](std::size_t index) const noexcept
    {
        return data_[index];
    }
};

/**
 * @brief Inline storage with a runtime size and a fixed maximum capacity.
 */
template<class T, Bounded Storage>
class StorageBuffer<T, Storage>
{
public:
    /// @brief Maximum number of elements held inline.
    static constexpr std::size_t Capacity =
        StorageTraits<T, Storage>::capacity;

private:
    std::array<T, Capacity> data_{};
    std::size_t size_ = 0;

public:
    /// @brief Constructs an empty, zero-initialized buffer.
    StorageBuffer()
    {
        data_.fill(T{});
    }

    /**
     * @brief Constructs a buffer with the requested runtime size.
     * @throws StorageOverflow if count exceeds capacity.
     */
    explicit StorageBuffer(std::size_t count)
    {
        resize(count);
    }

    /// @brief Returns the number of active elements.
    std::size_t size() const noexcept
    {
        return size_;
    }

    /// @brief Returns the fixed inline capacity.
    std::size_t capacity() const noexcept
    {
        return Capacity;
    }

    /**
     * @brief Changes the active element count, zero-initializing new elements.
     * @throws StorageOverflow if count exceeds capacity.
     */
    void resize(std::size_t count)
    {
        if (count > Capacity)
        {
            throw StorageOverflow(
                "Controlpp: Bounded storage capacity exceeded");
        }
        for (std::size_t i = size_; i < count; ++i)
        {
            data_[i] = T{};
        }
        for (std::size_t i = count; i < size_; ++i)
        {
            data_[i] = T{};
        }
        size_ = count;
    }

    /**
     * @brief Changes the active element count, filling newly added elements.
     * @throws StorageOverflow if count exceeds capacity.
     */
    void resize(std::size_t count, const T& value)
    {
        if (count > Capacity)
        {
            throw StorageOverflow(
                "Controlpp: Bounded storage capacity exceeded");
        }
        for (std::size_t i = size_; i < count; ++i)
        {
            data_[i] = value;
        }
        for (std::size_t i = count; i < size_; ++i)
        {
            data_[i] = T{};
        }
        size_ = count;
    }

    /**
     * @brief Checks whether the requested capacity is supported.
     * @throws StorageOverflow if count exceeds capacity.
     */
    void reserve(std::size_t count)
    {
        if (count > Capacity)
        {
            throw StorageOverflow(
                "Controlpp: Bounded storage capacity exceeded");
        }
    }

    /// @brief Resets all elements and sets the active size to zero.
    void clear() noexcept
    {
        data_.fill(T{});
        size_ = 0;
    }

    /// @brief Does nothing because bounded storage cannot release capacity.
    void shrink_to_fit() noexcept
    {
    }

    /// @brief Returns a pointer to the first inline element.
    T* data() noexcept
    {
        return data_.data();
    }

    /// @brief Returns a const pointer to the first inline element.
    const T* data() const noexcept
    {
        return data_.data();
    }

    /// @brief Returns an active element by index without bounds checking.
    T& operator[](std::size_t index) noexcept
    {
        return data_[index];
    }

    /// @brief Returns a const active element by index without bounds checking.
    const T& operator[](std::size_t index) const noexcept
    {
        return data_[index];
    }
};

/**
 * @brief Dynamically allocated contiguous storage backed by std::vector.
 *
 * Capacity is retained when the buffer is cleared and can be controlled with
 * reserve() and shrink_to_fit().
 */
template<class T, Dynamic_t Storage>
class StorageBuffer<T, Storage>
{
private:
    std::vector<T> data_;

public:
    /// @brief Constructs an empty buffer.
    StorageBuffer() = default;

    /// @brief Constructs a buffer with count zero-initialized elements.
    explicit StorageBuffer(std::size_t count)
    {
        resize(count);
    }

    /// @brief Returns the number of active elements.
    std::size_t size() const noexcept
    {
        return data_.size();
    }

    /// @brief Returns the currently allocated element capacity.
    std::size_t capacity() const noexcept
    {
        return data_.capacity();
    }

    /// @brief Changes the active size and zero-initializes newly added items.
    void resize(std::size_t count)
    {
        data_.resize(count, T{});
    }

    /// @brief Changes the active size and fills newly added items with value.
    void resize(std::size_t count, const T& value)
    {
        data_.resize(count, value);
    }

    /// @brief Ensures capacity is at least count without changing size.
    void reserve(std::size_t count)
    {
        data_.reserve(count);
    }

    /// @brief Removes all active elements but retains allocated capacity.
    void clear() noexcept
    {
        data_.clear();
    }

    /// @brief Requests that excess allocated capacity be released.
    void shrink_to_fit()
    {
        data_.shrink_to_fit();
    }

    /// @brief Returns a pointer to the first active element, or nullptr if empty.
    T* data() noexcept
    {
        return data_.data();
    }

    /// @brief Returns a const pointer to the first element, or nullptr if empty.
    const T* data() const noexcept
    {
        return data_.data();
    }

    /// @brief Returns an element by index without bounds checking.
    T& operator[](std::size_t index) noexcept
    {
        return data_[index];
    }

    /// @brief Returns a const element by index without bounds checking.
    const T& operator[](std::size_t index) const noexcept
    {
        return data_[index];
    }
};

} // namespace controlpp
