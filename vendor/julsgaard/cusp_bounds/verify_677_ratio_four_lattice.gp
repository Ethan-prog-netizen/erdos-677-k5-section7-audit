\\ Load after the matrix produced by verify_677_ratio_four_lattice.py.
\\ The Python verifier encloses the logarithms and checks the centered search.
default(recover, 0); \\ A failed check stops gp with exit status 1.
read("verify_677_genus2_lattice.gp");
{
my(scale_bits=15104,coefficient_bits=3745,index_bits=938,search_bits=23479);
my(lower=centered_lattice_length_bits(lattice_rows,6,scale_bits));
if(lower<coefficient_bits+6 || scale_bits+index_bits+9-lower>2*search_bits,
    error("Insufficient lattice separation"));
print("Certified lattice length at least 2^",lower," and X < 2^",(scale_bits+index_bits+9-lower)/2,".");
print("Ratio four is excluded by the verified centered search.");
}
