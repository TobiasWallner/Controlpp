#pragma once

#include <array>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include <Eigen/Core>

namespace controlpp
{

enum class EStorageType
{
    Static,
    Bounded,
    Dynamic
};

struct Static
{
    std::size_t size;
};

struct Bounded
{
    std::size_t size;
};

struct Dynamic_t
{
};

inline constexpr Dynamic_t Dynamic;

template<class T, auto Storage>
struct StorageTraits;

template<class T, Static Storage>
struct StorageTraits<T, Storage>
{
    static_assert(Storage.size > 0,
                  "Controlpp: Static storage must have a positive capacity");

    static constexpr EStorageType type = EStorageType::Static;
    static constexpr std::size_t capacity = Storage.size;
};

template<class T, std::integral auto Capacity>
struct StorageTraits<T, Capacity>
{
    static_assert(Capacity > 0,
                  "Controlpp: Static storage must have a positive capacity");

    static constexpr EStorageType type = EStorageType::Static;
    static constexpr std::size_t capacity =
        static_cast<std::size_t>(Capacity);
};

template<class T, Bounded Storage>
struct StorageTraits<T, Storage>
{
    static_assert(Storage.size > 0,
                  "Controlpp: Bounded storage must have a positive capacity");

    static constexpr EStorageType type = EStorageType::Bounded;
    static constexpr std::size_t capacity = Storage.size;
};

template<class T, Dynamic_t Storage>
struct StorageTraits<T, Storage>
{
    static constexpr EStorageType type = EStorageType::Dynamic;
    static constexpr std::size_t capacity =
        std::numeric_limits<std::size_t>::max();
};

class StorageOverflow : public std::length_error
{
public:
    using std::length_error::length_error;
};

template<class T, auto Storage>
class StorageBuffer;

template<class T, Static Storage>
class StorageBuffer<T, Storage>{
public:
    static constexpr std::size_t Capacity =
        StorageTraits<T, Storage>::capacity;

    using array_type = std::array<T, Capacity>;

private:
    array_type data_{};

public:

    /// @brief Constructs a buffer initialised with zero elements
    StorageBuffer(){data_.fill(T{});}

    /// @brief Constructs a buffer with count number of elements
    /// @param count The number of elements that should be in the buffer
    StorageBuffer(std::size_t count){resize(count);}

    /// @brief Returns the size of elements in use 
    std::size_t size() const noexcept{return Capacity;}

    /// @brief Returns the capacity of the buffer 
    /// @details That is the currently allocated number of elementes. 
    ///          Aka.: The number of elements that can be used without re-allocation.
    std::size_t capacity() const noexcept{return Capacity;}

    /// @brief Resizes the container
    /// @details Clears all elements outside the resized count
    /// @param count Resizes to this number of elements
    /// @throws StorageOverflow if `count > Capacity`
    void resize(std::size_t count){
        if (count > Capacity){
            throw StorageOverflow("Controlpp: Static storage capacity exceeded");
        }
        for (std::size_t i = count; i < size(); ++i){
            data_[i] = T{};
        }
    }

    /// @brief Reserves memory
    /// @param count Reserves at least count many elements for the buffer
    void reserve(std::size_t count){
        if (count > Capacity){
            throw StorageOverflow("Controlpp: Static storage capacity exceeded");
        }
    }

    /// @brief clears the storage by setting all elements to zero
    /// @details Does not free memory
    void clear() noexcept{data_.fill(T{});}

    /// @brief Reduces the allocated memory to the current size
    void shrink_to_fit() noexcept{}

    /// @brief Returs a pointer to the data 
    T* data() noexcept{return data_.data();}

    /// @brief Returns a pointer to the data
    const T* data() const noexcept{return data_.data();}

    /// @brief Returns a reference to the the element at the index
    /// @param index The index to an element
    T& operator[](std::size_t index) noexcept{return data_[index];}

    /// @brief Returns a const-reference to the the element at the index
    /// @param index The index to an element
    const T& operator[](std::size_t index) const noexcept{return data_[index];}
};

template<class T, std::integral auto Capacity>
class StorageBuffer<T, Capacity>{
public:
    static constexpr std::size_t BufferCapacity = static_cast<std::size_t>(Capacity);

private:
    std::array<T, BufferCapacity> data_{};

public:

    StorageBuffer() {data_.fill(T{});}

    StorageBuffer(std::size_t count){resize(count);}

    std::size_t size() const noexcept{return BufferCapacity;}

    std::size_t capacity() const noexcept{return BufferCapacity;}

    void resize(std::size_t count)
    {
        if (count > BufferCapacity){
            throw StorageOverflow("Controlpp: Static storage capacity exceeded");
        }
        for (std::size_t i = count; i < size(); ++i){
            data_[i] = T{};
        }
    }

    void reserve(std::size_t count){
        if (count > BufferCapacity){
            throw StorageOverflow("Controlpp: Static storage capacity exceeded");
        }
    }

    void clear() noexcept{data_.fill(T{});}

    void shrink_to_fit() noexcept{}

    T* data() noexcept{return data_.data();}
    const T* data() const noexcept{return data_.data();}

    T& operator[](std::size_t index) noexcept{return data_[index];}
    const T& operator[](std::size_t index) const noexcept{return data_[index];}
};

template<class T, Bounded Storage>
class StorageBuffer<T, Storage>
{
public:
    static constexpr std::size_t Capacity = StorageTraits<T, Storage>::capacity;

private:
    std::array<T, Capacity> data_{};
    std::size_t size_ = 0;

public:
    StorageBuffer(){data_.fill(T{});}

    StorageBuffer(std::size_t count){resize(count);}

    std::size_t size() const noexcept{return size_;}

    std::size_t capacity() const noexcept{return Capacity;}

    void resize(std::size_t count){
        if (count > Capacity){
            throw StorageOverflow("Controlpp: Bounded storage capacity exceeded");
        }
        for (std::size_t i = size_; i < count; ++i){
            data_[i] = T{};
        }
        for (std::size_t i = count; i < size_; ++i){
            data_[i] = T{};
        }
        size_ = count;
    }

    void reserve(std::size_t count){
        if (count > Capacity){
            throw StorageOverflow("Controlpp: Bounded storage capacity exceeded");
        }
    }

    void clear() noexcept{
        data_.fill(T{});
        size_ = 0;
    }

    void shrink_to_fit() noexcept{}

    T* data() noexcept{return data_.data();}

    const T* data() const noexcept{return data_.data();}

    T& operator[](std::size_t index) noexcept{return data_[index];}

    const T& operator[](std::size_t index) const noexcept{return data_[index];}
};

template<class T, Dynamic_t Storage>
class StorageBuffer<T, Storage>
{
private:
    std::vector<T> data_;

public:
    StorageBuffer() = default;

    StorageBuffer(std::size_t count){resize(count);}

    std::size_t size() const noexcept{return data_.size();}

    std::size_t capacity() const noexcept{return data_.capacity();}

    void resize(std::size_t count){data_.resize(count, T{});}

    void reserve(std::size_t count){data_.reserve(count);}

    void clear() noexcept{data_.clear();}

    void shrink_to_fit(){data_.shrink_to_fit();}

    T* data() noexcept{return data_.data();}
    const T* data() const noexcept{return data_.data();}

    T& operator[](std::size_t index) noexcept{return data_[index];}
    const T& operator[](std::size_t index) const noexcept{return data_[index];}
};


} // namespace controlpp
