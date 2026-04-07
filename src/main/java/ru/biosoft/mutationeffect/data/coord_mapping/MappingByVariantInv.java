package ru.biosoft.mutationeffect.data.coord_mapping;

import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.data.Interval;

//Assumes that source coord system is zero based
public class MappingByVariantInv implements CoordinateMapping {
	
	private Variant v;
	private Interval inputBounds;
	private Interval outputBounds;
	public MappingByVariantInv(Variant v, int refChrLength)
	{
		this.v = v;
		int altChrLength = refChrLength - v.ref.length() + v.alt.length();
		this.inputBounds = new Interval(0, altChrLength-1);
		this.outputBounds = new Interval(0, refChrLength-1);
	}

	@Override
	//map from pos in alt to pos in ref. sequence
	public int get(int x) {
		if(v.ref.length() == v.alt.length())
			return x;
		if(v.isInsertion())
		{
			if(x <= v.pos)
				return x;
			else if(x < v.pos + v.alt.length())
				return -1;
			else
				return x - v.alt.length();
		}else
		{
			if(x < v.pos)
				return x;
			if(x >= v.pos + v.alt.length())
				return x + v.ref.length() - v.alt.length();
			return -1;
		}
	}

	@Override
	public Interval getInputBounds() {
		return inputBounds;
	}

	@Override
	public Interval getOutputBounds() {
		return outputBounds;
	}

}
