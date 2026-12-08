#pragma once

#include <concepts>
#include <exception>
#include <initializer_list>
#include <utility>
#include <utility>

#include <Eigen/Dense>

#include <controlpp/Storage.hpp>
#include <controlpp/Vector.hpp>

namespace controlpp{


    /**
     * @brief Polynom
     * 
     * Examples:
     * @code{.cpp}
     *  using namespace controlpp;
     *  Polynom<double, 3> p1; // polynom with 3 statically allocated coefficients grows with operations like multiplications
     *  Polynom<double, 3> p2; // polynomial with 3 statically allocated coefficients
     *  Polynom<double, Bounded<4>> p3;// polynom with 4 statically allocated coefficients, does not grow with operations
     *  Polynom<double, Dynamic>
     * @endcode
     * 
     */
    template<class T, auto Storage>
    class NewPolynom{
        public:
            using value_type = T;
            using vector_type = controlpp::Vector<T, Storage>;
            using size_type = std::size_t;
            using iterator = T*;
            using const_iterator = const T*;
            using reverse_iterator = std::reverse_iterator<iterator>;
            using const_reverse_iterator = std::reverse_iterator<const_iterator>;

        private:

            vector_type vector_;
        public:

            NewPolynom(){
                this->vector_.setZero();
            };

            template<std::convertible_to<T> U>
            NewPolynom(const std::initializer_list<U>& ilist){
                this->assign(ilist);
            }

            template<std::convertible_to<T> U>
            NewPolynom(const U* data, std::size_t size){
                this->assign(data, size);
            }

            template<std::ranges::input_range R>
            requires(!std::is_array_v<std::remove_cvref_t<R>>)
            NewPolynom(R&& range){this->assign(range);}

            template<std::size_t Count>
            NewPolynom(const T (&values)[Count]){this->assign(values);}

            template<class U, int Rows, int Cols>
            requires(Rows == 1 || Cols == 1)
            NewPolynom(const Eigen::Matrix<U, Rows, Cols>& values){this->assign(values);};


            template<std::convertible_to<T> U>
            NewPolynom& operator=(const std::initializer_list<U>& ilist){
                this->assign(ilist);
                return *this;
            }

            template<std::convertible_to<T> U>
            void assign(const std::initializer_list<U>& ilist){
                this->assign(ilist.begin(), ilist.end());
            }

            template<std::convertible_to<T> U>
            void assign(const U* data, std::size_t size){
                this->resize(size);
                std::size_t i = 0;
                for(; (i != this->size()) && (i != size); ++i){
                    this->at(i) = data[i];
                }
                for(; (i != this->size()); ++i){
                    this->at(i) = T(0);
                }
            }

            template<class Itr>
            void assign(Itr first, Itr last){
                this->resize(std::distance(first, last));
                auto this_itr = this->begin();
                for(; (first != last) && (this_itr != this->end()); ++this_itr, (void)++first){
                    *this_itr = *first;
                }
                for(; (this_itr != this->end()); ++this_itr){
                    *this_itr = T(0);
                }
            }

            template<std::ranges::input_range R>
            requires(!std::is_array_v<std::remove_cvref_t<R>>)
            void assign_range(R&& range){this->assign(range.begin(), range.end());}

            template<std::size_t Count>
            void assign(const T (&values)[Count]){this->assign(values, Count);}

            template<class U, int Rows, int Cols>
            requires(Rows == 1 || Cols == 1)
            void assign(const Eigen::Matrix<U, Rows, Cols>& values){this->assign(values.data(), values.size());}

            std::size_t size() const { return this->vector_.size(); }

            std::size_t capacity() const { 
                if constexpr (StorageTraits<Storage>::type == EStorageType::Static){
                    return StorageTraits<Storage>::capacity;
                }else if constexpr (StorageTraits<Storage>::type == EStorageType::Bounded){
                    return StorageTraits<Storage>::capacity;
                }else { // dynamic 
                    return this->size(); // eigen allocates exact sizes for dynamic vectors - change this once a propper dynamic capacity has been implemented
                }   
            }

            void resize(std::size_t n){
                if constexpr (StorageTraits<Storage>::type == EStorageType::Static){
                    if(this->size() < n){
                        throw std::invalid_argument("Controlpp: Cannot resize static storage");
                    }
                    // zero remaining elements
                    for(std::size_t i = n; i < this->size(); ++i){
                        this->at(i) = 0;
                    }
                }else if constexpr (StorageTraits<Storage>::type == EStorageType::Bounded){
                    if(n > this->capacity()){
                        throw std::invalid_argument("Controlpp: Cannot resize bounded storage past its capacity");
                    }
                    this->vector_.resize(n);
                }else { // dynamic 
                    this->vector_.resize(n);
                }
            }

            T& operator[] (std::size_t n) {return this->vector_[n];}
            const T& operator[] (std::size_t n) const {return this->vector_[n];}

            inline T& at(std::size_t n) {return this->vector_[n];}
            inline const T& at(std::size_t n) const {return this->vector_[n];}

            void set_zero(){
                if constexpr (StorageTraits<Storage>::type == EStorageType::Static){
                    this->vector_.setZero();    
                }else if constexpr (StorageTraits<Storage>::type == EStorageType::Bounded){
                    this->resize(1);
                    this->vector_.setZero();
                }else { // dynamic 
                    this->resize(1);
                    this->vector_.setZero();
                }
            }

            vector_type& vector() {return this->vector_;}
            const vector_type& vector() const {return this->vector_;}

            T* begin() {return this->vector_.data();}
            const T* begin() const {return this->vector_.data();}
            const T* cbegin() const {return this->vector_.data();}

            T* end() {return this->begin() + this->size();}
            const T* end() const {return this->begin() + this->size();}
            const T* cend() const {return this->begin() + this->size();}

            reverse_iterator rbegin() noexcept{return reverse_iterator(end());}
            const_reverse_iterator rbegin() const noexcept{return const_reverse_iterator(end());}
            const_reverse_iterator crbegin() const noexcept{return const_reverse_iterator(cend());}

            reverse_iterator rend() noexcept{return reverse_iterator(begin());}
            const_reverse_iterator rend() const noexcept{return const_reverse_iterator(begin());}
            const_reverse_iterator crend() const noexcept{return const_reverse_iterator(cbegin());}

            T* data() {return this->vector_.data();}
            const T* data() const {return this->vector_.data();}

            std::size_t order() const {
                // search first non null element.
                std::size_t i = this->size();
                if(i <= 1){
                    return 0;
                }
                --i; // i is now pointing at the last element instead of past it

                while((i > 1) && (this->at(i) == T(0))){
                    --i;
                }
                if(this->at(i) == T(0)){
                    --i;
                }

                return i;
            }


            /**
             * @brief Sets all values with a smaller magnitude to zero and resizes to fit.
             */
            void trim(const T& value){
                for(T& elem : *this){
                    if(std::abs(elem) < std::abs(value)){
                        elem = T(0);
                    }
                }

                if constexpr (StorageTraits<Storage>::type != EStorageType::Static){
                    this->resize(this->order() + 1);
                }
            }

            void trim(){
                if constexpr (StorageTraits<Storage>::type != EStorageType::Static){
                    this->resize(this->order() + 1);
                }
            }

            template<class U>
            auto eval(const U& x) const -> decltype(T{} * x + T{}){
                using ResultType = decltype(T{} * x + T{});
                ResultType result{};
                for(auto itr = this->crbegin(); itr != this->crend(); ++itr){
                    result = result * x + *itr;
                }
                return result;
            }

            template<class U>
            auto operator()(const U& x) const -> decltype(this->eval(x)){
                return this->eval(x);
            }

            T eval(const T& x){
                T result{};
                for(auto itr = this->crbegin(); itr != this->crend(); ++itr){
                    result = result * x + *itr;
                }
                return result;
            }

            T operator()(const T& x) const {
                return this->eval(x);
            }

    };

    // Operator +
    // -----------------------------------------------------------------------------------------------------

    template<auto S1, auto S2>
    consteval auto polynomial_addition_storage()
    {
        constexpr EStorageType kind1 = StorageTraits<S1>::type;
        constexpr EStorageType kind2 = StorageTraits<S2>::type;
        constexpr std::size_t capacity1 = StorageTraits<S1>::capacity;
        constexpr std::size_t capacity2 = StorageTraits<S2>::capacity;
        constexpr std::size_t max_capacity = ((capacity1 > capacity2) ? capacity1 : capacity2);

        if constexpr (kind1 == EStorageType::Dynamic ||
                      kind2 == EStorageType::Dynamic)
        {
            return Dynamic;
        }
        else if constexpr (kind1 == EStorageType::Bounded ||
                           kind2 == EStorageType::Bounded)
        {
            return Bounded{max_capacity};
        }
        else
        {
            return max_capacity;
        }
    }

    template<class T1, class T2, auto S1, auto S2>
    auto operator+(const NewPolynom<T1, S1>& p1, const NewPolynom<T2, S2>& p2)
        -> NewPolynom<decltype(std::declval<T1>() + std::declval<T2>()), polynomial_addition_storage<S1, S2>()>
    {
        using result_value_type = decltype(std::declval<T1>() + std::declval<T2>());
        constexpr auto result_storage = polynomial_addition_storage<S1, S2>();
        NewPolynom<result_value_type, result_storage> result;

        const std::size_t result_size = (p1.size() > p2.size()) ? p1.size() : p2.size();
        if constexpr (StorageTraits<result_storage>::type != EStorageType::Static){
            result.resize(result_size);
        }

        for (std::size_t i = 0; i < result_size; ++i){
            const result_value_type lhs = (i < p1.size()) ? static_cast<result_value_type>(p1[i]) : result_value_type{};
            const result_value_type rhs = (i < p2.size()) ? static_cast<result_value_type>(p2[i]) : result_value_type{};
            result[i] = lhs + rhs;
        }
        result.trim(); // trim to check if therms have cancelled
        return result;
    }

    template<class T1, class T2, auto S2>
    auto operator-(NewPolynom<T1, Dynamic>&& p1, const NewPolynom<T2, S2>& p2)
        -> NewPolynom<decltype(std::declval<T1>() + std::declval<T2>()), Dynamic>
    {
        const std::size_t result_size = (p1.size() > p2.size()) ? p1.size() : p2.size();
        p1.resize(result_size);

        for (std::size_t i = 0; i < p2.size(); ++i){
            p1[i] += p2[i];
        }

        p1.trim(); // trim to check if therms have cancelled
        return p1;
    }

    template<class T1, class T2, auto S1>
    auto operator-(const NewPolynom<T1, S1>& p1, NewPolynom<T2, Dynamic>&& p2)
        -> NewPolynom<decltype(std::declval<T1>() + std::declval<T2>()), Dynamic>
    {
        const std::size_t result_size = (p1.size() > p2.size()) ? p1.size() : p2.size();
        p2.resize(result_size);

        for (std::size_t i = 0; i < p1.size(); ++i){
            p2[i] = p1[i] + p2[i];
        }
        
        p2.trim(); // trim to check if therms have cancelled
        return p2;
    }

    template<class T1, class T2>
    auto operator+(NewPolynom<T1, Dynamic>&& p1, NewPolynom<T2, Dynamic>&& p2)
        -> NewPolynom<decltype(std::declval<T1>() + std::declval<T2>()), Dynamic>
    {
        const std::size_t result_size = (p1.size() > p2.size()) ? p1.size() : p2.size();
        if(p1.size() > p2.size()){
            p1.resize(result_size);
            for (std::size_t i = 0; i < p1.size(); ++i){
                p1[i] = p1[i] + p2[i];
            }
            p1.trim(); // trim to check if therms have cancelled
            return p1;
        }else{
            p2.resize(result_size);
            for (std::size_t i = 0; i < p1.size(); ++i){
                p2[i] = p1[i] + p2[i];
            }
            p2.trim(); // trim to check if therms have cancelled
            return p2;
        }
    }

    // operator -
    // ---------------------------------------------------------------------------------------------------------------------

    template<class T1, class T2, auto S1, auto S2>
    auto operator-(const NewPolynom<T1, S1>& p1, const NewPolynom<T2, S2>& p2)
        -> NewPolynom<decltype(std::declval<T1>() - std::declval<T2>()), polynomial_addition_storage<S1, S2>()>
    {
        using result_value_type = decltype(std::declval<T1>() - std::declval<T2>());
        constexpr auto result_storage = polynomial_addition_storage<S1, S2>();
        NewPolynom<result_value_type, result_storage> result;

        const std::size_t result_size = (p1.size() > p2.size()) ? p1.size() : p2.size();
        if constexpr (StorageTraits<result_storage>::type != EStorageType::Static){
            result.resize(result_size);
        }

        for (std::size_t i = 0; i < result_size; ++i){
            const result_value_type lhs = (i < p1.size()) ? static_cast<result_value_type>(p1[i]) : result_value_type{};
            const result_value_type rhs = (i < p2.size()) ? static_cast<result_value_type>(p2[i]) : result_value_type{};
            result[i] = lhs - rhs;
        }
        result.trim(); // trim to check if therms have cancelled
        return result;
    }

    template<class T1, class T2, auto S2>
    auto operator-(NewPolynom<T1, Dynamic>&& p1, const NewPolynom<T2, S2>& p2)
        -> NewPolynom<decltype(std::declval<T1>() - std::declval<T2>()), Dynamic>
    {
        const std::size_t result_size = (p1.size() > p2.size()) ? p1.size() : p2.size();
        p1.resize(result_size);

        for (std::size_t i = 0; i < p2.size(); ++i){
            p1[i] -= p2[i];
        }

        p1.trim(); // trim to check if therms have cancelled
        return p1;
    }

    template<class T1, class T2, auto S1>
    auto operator-(const NewPolynom<T1, S1>& p1, NewPolynom<T2, Dynamic>&& p2)
        -> NewPolynom<decltype(std::declval<T1>() - std::declval<T2>()), Dynamic>
    {
        const std::size_t result_size = (p1.size() > p2.size()) ? p1.size() : p2.size();
        p2.resize(result_size);

        for (std::size_t i = 0; i < p1.size(); ++i){
            p2[i] = p1[i] - p2[i];
        }
        
        p2.trim(); // trim to check if therms have cancelled
        return p2;
    }

    template<class T1, class T2>
    auto operator-(NewPolynom<T1, Dynamic>&& p1, NewPolynom<T2, Dynamic>&& p2)
        -> NewPolynom<decltype(std::declval<T1>() - std::declval<T2>()), Dynamic>
    {
        const std::size_t result_size = (p1.size() > p2.size()) ? p1.size() : p2.size();
        if(p1.size() > p2.size()){
            p1.resize(result_size);
            for (std::size_t i = 0; i < p1.size(); ++i){
                p1[i] = p1[i] - p2[i];
            }
            p1.trim(); // trim to check if therms have cancelled
            return p1;
        }else{
            p2.resize(result_size);
            for (std::size_t i = 0; i < p1.size(); ++i){
                p2[i] = p1[i] - p2[i];
            }
            p2.trim(); // trim to check if therms have cancelled
            return p2;
        }
    }

    // Formating
    // ---------------------------------------------------------------------------------------

} // namespace name
