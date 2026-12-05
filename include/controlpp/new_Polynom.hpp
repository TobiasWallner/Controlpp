#pragma once

#include <concepts>
#include <exception>
#include <initializer_list>

#include <Eigen/Dense>

namespace controlpp{


    enum class EStorageType{Static, Bounded, Dynamic};
    struct Static{
        std::size_t size;
    };
    struct Bounded{
        std::size_t size;
    };
    struct Dynamic_t{};
    constexpr Dynamic_t Dynamic;

    template<class T, auto StorageType = Dynamic>
    struct StorageSelector;

    template<class T, Static S>
    struct StorageSelector<T, S>{
        static constexpr EStorageType etype = EStorageType::Static;
        using type = Eigen::Matrix<T, S.size, 1>;
    };

    template<class T, std::integral auto N>
    struct StorageSelector<T, N>{
        static constexpr EStorageType etype = EStorageType::Static;
        using type = Eigen::Matrix<T, N, 1>;
    };

    template<class T, Bounded B>
    struct StorageSelector<T, B>{
        static constexpr EStorageType etype = EStorageType::Bounded;
        using type = Eigen::Matrix<T, Eigen::Dynamic, 1, 0, B.size, 1>;
    };

    template<class T, Dynamic_t D>
    struct StorageSelector<T, D>{
        static constexpr EStorageType etype = EStorageType::Dynamic;
        using type = Eigen::Matrix<T, Eigen::Dynamic, 1>;
    };


    /**
     * @brief Polynom
     * 
     * Examples:
     * @code{.cpp}
     *  using namespace controlpp;
     *  Polynom<double, 3> p1; // polynom with 3 statically allocated coefficients grows with operations like multiplications
     *  Polynom<double, Static<3>> p2; // polynom with 3 statically allocated coefficients grows with operations like multiplications
     *  Polynom<double, Bounded<4>> p3;// polynom with 4 statically allocated coefficients, does not grow with operations
     *  Polynom<double, Dynamic>
     * @endcode
     * 
     */
    template<class T, auto Storage>
    class NewPolynom{
        public:

            using vector_type = StorageSelector<T, Storage>::type;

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

            template<std::convertible_to<T> U>
            NewPolynom& operator=(std::initializer_list<U>& ilist){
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

            std::size_t size() const { return this->vector_.size(); }

            std::size_t capacity() const { 
                if constexpr (StorageSelector<T, Storage>::etype == EStorageType::Static){
                    return vector_type::MaxRowsAtCompileTime;
                }else if constexpr (StorageSelector<T, Storage>::etype == EStorageType::Bounded){
                    return vector_type::MaxRowsAtCompileTime;
                }else { // dynamic 
                    return this->size(); // eigen allocates exact sizes for dynamic vectors - change this once a propper dynamic capacity has been implemented
                }
                
            }

            void resize(std::size_t n){
                if constexpr (StorageSelector<T, Storage>::etype == EStorageType::Static){
                    if(this->size() < n){
                        throw std::invalid_argument("Controlpp: Cannot resize static storage");
                    }
                    // zero remaining elements
                    for(std::size_t i = n; i < this->size(); ++i){
                        this->at(i) = 0;
                    }
                }else if constexpr (StorageSelector<T, Storage>::etype == EStorageType::Bounded){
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

            T& at(std::size_t n) {return this->vector_[n];}
            const T& at(std::size_t n) const {return this->vector_[n];}

            void set_zero(){
                if constexpr (StorageSelector<T, Storage>::etype == EStorageType::Static){
                    this->vector_.setZero();    
                }else if constexpr (StorageSelector<T, Storage>::etype == EStorageType::Bounded){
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
            const T* cbegin() const {return this->vector_.date();}

            T* end() {return this->begin() + this->size();}
            const T* end() const {return this->begin() + this->size();}
            const T* cend() const {return this->begin() + this->size();}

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
            }

    };

} // namespace name
