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
enum class EStorageType{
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
 * @brief Compile-time metadata for a storage policy.
 *
 * @tparam Storage Storage policy value, such as `Static{4}`, `Bounded{8}`,
 *         or `Dynamic`.
 */
template<auto Storage>
struct StorageTraits;

/**
 * @brief Storage metadata for an explicitly-sized static policy.
 */
template<Static Storage>
struct StorageTraits<Storage>
{
    static_assert(Storage.size > 0,
                  "Controlpp: Static storage must have positive capacity");

    static constexpr EStorageType type = EStorageType::Static;
    static constexpr std::size_t capacity = Storage.size;
};

/**
 * @brief Storage metadata for an integral static-capacity shorthand.
 */
template<std::integral auto Capacity>
struct StorageTraits<Capacity>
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
template<Bounded Storage>
struct StorageTraits<Storage>{
    static_assert(Storage.size > 0, "Controlpp: Bounded storage must have positive capacity");

    static constexpr EStorageType type = EStorageType::Bounded;
    static constexpr std::size_t capacity = Storage.size;
};

/**
 * @brief Storage metadata for dynamically allocated storage.
 */
template<Dynamic_t Storage>
struct StorageTraits<Storage>{
    static constexpr EStorageType type = EStorageType::Dynamic;
    static constexpr std::size_t capacity = std::numeric_limits<std::size_t>::max();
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
        StorageTraits<Storage>::capacity;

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
        StorageTraits<Storage>::capacity;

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
 * @brief Dynamic storage with a 16-element small-buffer optimization.
 *
 * The buffer starts in inline storage. On the first request exceeding 16
 * elements, it moves to heap storage and uses that allocation until
 * shrink_to_fit() is called. If the active size then fits inline, shrink_to_fit
 * moves the values back to the inline buffer and releases the heap allocation.
 */
template<class T, Dynamic_t Storage>
class StorageBuffer<T, Storage>
{
public:
    /// @brief Number of elements kept inline before heap allocation is needed.
    static constexpr std::size_t InlineCapacity = 16;

private:
    std::array<T, InlineCapacity> inline_data_{};
    std::vector<T> heap_data_;
    std::size_t size_ = 0;
    bool using_heap_ = false;

public:
    /// @brief Constructs an empty buffer using inline storage.
    StorageBuffer()
    {
        inline_data_.fill(T{});
    }

    /// @brief Constructs a buffer with count zero-initialized elements.
    explicit StorageBuffer(std::size_t count)
    {
        resize(count);
    }

    /// @brief Returns the number of active elements.
    std::size_t size() const noexcept
    {
        return size_;
    }

    /// @brief Returns active storage capacity (16 inline or heap capacity).
    std::size_t capacity() const noexcept
    {
        return using_heap_ ? heap_data_.capacity() : InlineCapacity;
    }

    /// @brief Returns whether this buffer currently uses its heap allocation.
    bool using_heap() const noexcept
    {
        return using_heap_;
    }

    /// @brief Changes size and zero-initializes newly added elements.
    void resize(std::size_t count)
    {
        if (count > capacity())
        {
            reserve(count);
        }

        if (using_heap_)
        {
            heap_data_.resize(count, T{});
        }
        else
        {
            for (std::size_t i = size_; i < count; ++i)
            {
                inline_data_[i] = T{};
            }
            for (std::size_t i = count; i < size_; ++i)
            {
                inline_data_[i] = T{};
            }
        }
        size_ = count;
    }

    /// @brief Changes size and fills newly added elements with value.
    void resize(std::size_t count, const T& value)
    {
        if (count > capacity())
        {
            reserve(count);
        }

        if (using_heap_)
        {
            heap_data_.resize(count, value);
        }
        else
        {
            for (std::size_t i = size_; i < count; ++i)
            {
                inline_data_[i] = value;
            }
            for (std::size_t i = count; i < size_; ++i)
            {
                inline_data_[i] = T{};
            }
        }
        size_ = count;
    }

    /// @brief Ensures capacity without changing size; spills to heap if needed.
    void reserve(std::size_t count)
    {
        if (count <= capacity())
        {
            return;
        }

        if (!using_heap_)
        {
            std::vector<T> replacement;
            replacement.reserve(count);
            replacement.insert(
                replacement.end(), inline_data_.begin(),
                inline_data_.begin() + static_cast<std::ptrdiff_t>(size_));
            heap_data_.swap(replacement);
            using_heap_ = true;
        }
        else
        {
            heap_data_.reserve(count);
        }
    }

    /// @brief Removes active elements but retains current storage allocation.
    void clear() noexcept
    {
        if (using_heap_)
        {
            heap_data_.clear();
        }
        else
        {
            for (std::size_t i = 0; i < size_; ++i)
            {
                inline_data_[i] = T{};
            }
        }
        size_ = 0;
    }

    /// @brief Releases heap storage or returns to inline storage when it fits.
    void shrink_to_fit()
    {
        if (!using_heap_)
        {
            return;
        }

        if (size_ <= InlineCapacity)
        {
            for (std::size_t i = 0; i < size_; ++i)
            {
                inline_data_[i] = std::move(heap_data_[i]);
            }

            std::vector<T> empty;
            heap_data_.swap(empty);
            using_heap_ = false;
        }
        else
        {
            heap_data_.shrink_to_fit();
        }
    }

    /// @brief Returns a pointer to the first element in the active storage.
    T* data() noexcept
    {
        return using_heap_ ? heap_data_.data() : inline_data_.data();
    }

    /// @brief Returns a const pointer to the active storage.
    const T* data() const noexcept
    {
        return using_heap_ ? heap_data_.data() : inline_data_.data();
    }

    /// @brief Returns an element by index without bounds checking.
    T& operator[](std::size_t index) noexcept
    {
        return data()[index];
    }

    /// @brief Returns a const element by index without bounds checking.
    const T& operator[](std::size_t index) const noexcept
    {
        return data()[index];
    }
};

} // namespace controlpp
