package ru.biosoft.mutationeffect.mc;

import ru.biosoft.mutationeffect.data.Interval;
import ru.biosoft.mutationeffect.data.sequence.Sequence;

public class Site {
	Sequence seq;
	Interval location;
	
	public Site(Sequence seq, Interval location)
	{
		this.seq = seq;
		this.location = location;
	}
}
