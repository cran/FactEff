\name{autogenerate_design}
\alias{autogenerate_design}
\title{Autogenerate a blocked factorial design for given number of factors, factor levels, block size and replications}
\usage{autogenerate_design(n_factors, factor_levels, block_size, replications)}
\arguments{
\item{n_factors}{a positive integer, denoting number of factors}
\item{factor_levels}{a numeric vector with positive entries with length same as n_factors, elements denoting levels of factors}
\item{block_size}{a positive integer, denoting block size}
\item{replications}{a positive integer, denoting number of replications}
}
\examples{autogenerate_design(2,c(3,4),3,2)}
\value{Returns a blocked factorial design with columns representing blocks and entries representing treatment combinations}
\description{Autogenerate a blocked factorial design for given number of factors, factor levels, block size and replications}

